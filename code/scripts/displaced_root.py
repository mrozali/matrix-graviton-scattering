"""Off-axis and shifted charge checks for Section S2.6.

For one real pair of colors solve E L = -source on a commuting displaced
gap from the boson and fermion creator rows in tripleosc. Compare with the
kinetic and Yukawa calculation in the paper. Differentiate the response
before summing roots. All radii and momenta below are scaled to R=1.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from binaryosc import colors
from tripleosc import Edge, gamma, norm, eins, cof, acteven, act2

axes = np.eye(9)
spin = np.eye(16)
n = axes[-1]


def solve(edge, v):
    A, B = cof(v)
    U, bad = edge.oscillator(A, B)
    D, F, C, H, vacuum, density = edge.rows(A, B)
    L = -acteven(D+C, F+H, U)[0]/(2*edge.r)
    X, Y = act2(L, U)
    err = max(bad, norm(vacuum+density), norm(X+D[0]+C[0]), norm(Y+F[0]+H[0]))
    return L, U, err


def shifted(a, b, w, fast, slow):
    # All a*b rectangular colors. Use the derivative of the physical line,
    # at fixed normal, for the excited part C of the linear shifted column.
    e = Edge(None, None, binary=(w*n, fast, slow[:1]))
    Cb, Cf = [1j*Y[:, 0]/(2*w) for Y in (e.BY, e.FY)]
    kappa = a*b/w
    errors = []
    for v in spin:
        L, U, err = solve(e, v)
        A = gamma @ v
        tilt = np.zeros((9, e.m, e.m), dtype=complex)
        tilt[:8] = eins('asm,s,ain->imn', e.C, A[8], e.T)
        EC = acteven(Cb, Cf, U)
        comm = -eins('is,smn->imn', A, L)
        # Polarize the error of omitting only X_{3/2} T_3 in Sec. S2.6.
        defect = EC + tilt
        gram = eins('imn,jmn->ij', defect.conj(), defect)
        errors.append([err, norm(defect+comm), norm(gram-kappa*np.eye(9))])
    assert np.max(errors)<4.e-12
    return np.max(errors, axis=0).tolist()


def root_response(w, p, q, d, all_spins=False):
    e = Edge(None, None, binary=(d, p[:2], q[:1]))
    r = e.r
    yuk = (-.5j/r)*eins('asm,ist,ab,bin->tmn', e.C, gamma[:8], e.K[0], e.T)
    # Cross term in the longitudinal kinetic energy, in the fixed plane.
    orbit = w/(2*r*r)*eins('asm,i,ain->smn', e.C, d[:8], e.T)
    errors = []
    for v in (spin if all_spins else spin[:1]):
        L, _, err = solve(e, v)
        errors.append([err, norm(L-yuk-orbit), norm(L-yuk)])
    # The scalar spin Gram is a check, not a reduction imposed on the data.
    gram = eins('smn,tmn->st', L.conj(), L)
    assert norm(gram-np.trace(gram)*np.eye(16)/16)<2.e-12
    amp = -(gram @ gamma)
    c = w/d[-1]
    V = c*eins('asm,sk,ain->ikmn', e.C, gamma[-1], e.T)
    amp[:8] += 2*eins('ikmn,smn->isk', V.conj(), L).real
    metric = c*eins('aim,ajm->ij', e.T, e.T)
    amp[:8] += eins('ij,jsk->isk', metric, gamma[:8])
    return amp, np.max(errors,axis=0)


def linear(y, w):
    # First derivative of the full response. The last gamma acts on v.
    M = np.empty_like(gamma)
    M[-1] = 3*y[-1]*gamma[-1]
    Y = eins('i,ist->st', y[:8], gamma[:8])
    M[:8] = (-y[-1]*gamma[:8]+(gamma[:8]@Y+y[:8,None,None]*spin)@gamma[-1])/2
    return M/(w*w)


def derivative(fn, y):
    def centered(h):
        return (fn(h*y)-fn(-h*y))/(2*h)
    h = .0125
    a, b, c = [centered(h/k) for k in (1, 2, 4)]
    d, e = (4*b-a)/3, (4*c-b)/3
    result = (16*e-d)/15
    return result, norm(e-result)


def channel(a, b, rng):
    w, p, q = colors(a,b)
    def amp(y):
        return root_response(w,p,q,w*n+y)[0]
    y = rng.normal(size=9)
    y /= norm(y)
    _, errors = root_response(w,p,q,w*n+.27*y,True)
    assert max(errors[:2])<3.e-12 and errors[2]>.02
    # Reconstruct all 9x9x16x16 entries, including the antisymmetric spin
    # component which a gamma trace of the velocity would discard.
    diff = []
    for u in axes:
        response, change = derivative(amp,u)
        diff.append([norm(response-linear(u,w)),change])
    assert np.max(diff,axis=0)[0]<1.e-9 and np.max(diff,axis=0)[1]<1.e-7
    def internal(m):
        z = rng.normal(size=(m,9))*.21
        return z-z.mean(axis=0)
    pairs = (internal(a)[:,None,:]-internal(b)[None,:,:]).reshape(-1,9)
    pieces = np.stack([derivative(amp,u)[0] for u in pairs])
    residual = norm(pieces.sum(axis=0))
    before = norm(pieces)
    assert residual<1.e-9 and (a*b==1 or before>.1)
    traceful = np.stack([derivative(amp,u+.17*y)[0] for u in pairs]).sum(axis=0)
    assert norm(traceful-a*b*linear(.17*y,w))<1.e-9 and norm(traceful)>.1
    return dict(channel=[a,b], oscillator=errors[:2].tolist(), no_orbit=errors[2],
                derivative=np.max(diff,axis=0).tolist(), separate=before,
                summed=residual, traceful=norm(traceful), shifted=shifted(a,b,w,p,q))


def line_check():
    """Compare the missing term in Sec. S2.6 with the occupation amplitudes in Appendix B."""
    a, b, V, tau = sp.symbols('a b V tau',positive=True)
    mu = a/(a+1)
    w = sp.sqrt(1+tau**2)
    kappa = a*sp.sqrt(mu)
    radius = sp.sqrt(mu)*b*w
    momentum_sq = mu*V**2
    dot = mu*b*V*tau
    eps = V/b**2
    phase = -kappa*dot/(2*radius**3)
    missing = kappa*momentum_sq*phase**2/radius**3
    reduced = sp.simplify(missing/(b*eps**4))
    assert sp.simplify(reduced-a**3*tau**2/(4*w**9))==0
    # Shifted transport for a pair or a spin flip, including multiplicities.
    v0 = -a*tau/(2*w**3)
    total = 0
    for count, d in ((16*a,sp.sqrt(2)*tau/(4*w**2)),(8*a,1/(2*w**2))):
        v = -d/(2*w)
        dz = -(phase/eps)*v
        assert sp.simplify(2*w*dz-v0*d)==0
        total += count*2*w*dz**2
    assert sp.simplify(reduced-total)==0
    u = sp.Symbol('u',real=True)
    primitive = sp.integrate(a**3*u**2*(1-u**2)**2/4,u).subs(u,tau/w)
    assert sp.simplify(sp.diff(primitive,tau)-reduced)==0
    integral = sp.limit(primitive,tau,sp.oo)-sp.limit(primitive,tau,-sp.oo)
    assert sp.simplify(integral-4*a**3/105)==0
    return str(integral)


if __name__=='__main__':
    rng=np.random.default_rng(412715)
    rows=[channel(a,b,rng) for a,b in ((1,1),(2,1),(3,1),(2,2))]
    text=json.dumps(dict(channels=rows,integral=line_check()),indent=2,allow_nan=False)+'\n'
    (Path(__file__).resolve().parents[1]/'data'/'displaced_root.json').write_text(text)
    print(text,end='')
