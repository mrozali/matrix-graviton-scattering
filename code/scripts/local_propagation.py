"""Local current versus ordered evolution, Sec. 5.3 and Appendix D.

Independent finite spectral stress test. Both signs are integrated directly
in the eigenbasis, including resonant terms. No BFSS profiles are sampled.
A separate low mode checks the failure of weak convergence alone.
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, expm

NORM = np.linalg.norm
DATA = Path(__file__).resolve().parents[1]/'data'
P = 2*np.pi
# Fourier columns are consecutive frequencies -3,...,3 on [0,2*pi].
j = np.arange(-3,4)
grid = np.r_[0., .17, .43, 1., 1.51, 2.51, 3.93, 4.111, 5.71, P]


def L(D,wave):
    return D@wave + j*wave


def mask(A,wave):
    # a(t)=sin(t/2)^2 A. Leave room at the edges for multiplication.
    assert NORM(wave[:,[0,-1]])<1.e-12
    return A@(.5*wave-.25*(np.roll(wave,1,axis=1)+np.roll(wave,-1,axis=1)))


def commutator(D,A,wave):
    # [D,A] and -i a'(t), computed independently of L(aw).
    B = D@A-A@D
    derivative = (np.roll(wave,-1,axis=1)-np.roll(wave,1,axis=1))*.25
    return mask(B,wave)+A@derivative


def values(wave):
    return (wave@np.exp(1j*np.outer(j,grid))).T


def ordered(evals,V,source,sign):
    w = V.conj().T@source
    result = []
    for t in grid:
        l,r = (0,t) if sign==1 else (t,P)
        freq = evals[:,None]+j
        # Exact integral of each exponential over [l,r].
        primitive = (r-l)*np.exp(.5j*freq*(r+l))*np.sinc(freq*(r-l)/P)
        result.append(V@(np.exp(-1j*t*evals)*(primitive*w).sum(axis=1)))
    return np.array(result)


def peak(samples):
    return float(max(NORM(samples,axis=1)))


def test(n):
    # J is the bare inclusion. I adds O(1/n) in amplitude at frequency n.
    # D I-I D_X is small. D J-J D_X is not. A rotates no fast eigendirection
    # relative to its paired slow direction but does not commute with D_X.
    X = np.array([[.25, .7j],[-.7j,-1.1]])
    A = np.diag([.9,.31])
    B = np.diag([.9,.31,.9,.31])
    J = np.eye(4,2)
    C = np.diag([1.2,-.83])
    O = expm(np.block([[0*C,-C],[C,0*C]])/n)
    I = O@J
    E = X+np.diag([.47,-.21])/n
    s,V = eigh(E)
    vals = np.r_[s,n,-n]
    W = O@np.block([[V,0*V],[0*V,np.eye(2)]])
    D = (W*vals)@W.conj().T
    psi = np.zeros((2,len(j)),complex)
    psi[:,1:-1] = [[.07j,.27,1+.2j,-.1,.11],[.3,.1j,.12j,-.08,-.15j]]
    phys = J@psi
    phys[2:,1:6] += np.array([[.5j,.13,.17,.06j,-.41],[.14,-.24j,0,.35,.12]])/n
    u = mask(A,psi)
    Z = mask(B,phys)-I@u
    aF = mask(B,L(D,phys))
    d = mask(A,L(X,psi))
    residual = aF-L(D,Z)-J@d
    cut = commutator(D,B,phys)
    lift = L(D,I@u)-J@L(X,u)
    mismatch = cut-J@commutator(X,A,psi)
    algebra = peak(values(residual-lift+mismatch))
    assert algebra<1.e-13
    assert peak(values(Z)[[0,-1]])<1.e-13
    rows = []
    for sign in (-1,1):
        def prop(f):
            return ordered(vals,W,f,sign)
        raw = prop(aF)
        diff = raw-prop(J@d)
        endpoint = -1j*sign*values(Z)
        err = peak(diff-endpoint-prop(residual))
        wrong = peak(diff-endpoint-prop(lift+J@commutator(X,A,psi)))
        # Independent upper bound by L^infty norm of Z plus Fourier
        # triangle bound on the L^1 norm of the remainder.
        bound = NORM(Z,axis=0).sum()+P*NORM(residual,axis=0).sum()
        assert err<2.e-12 and peak(diff)<bound and wrong>.1
        rows.append(dict(sign=sign,endpoint_error=err, propagated=peak(diff),
                         bound=float(bound), missing_mask_derivative=wrong))
    out = dict(n=n,identity=algebra,source=peak(values(aF-J@d)),
               wave=peak(values(Z)),remainder=peak(values(residual)),orders=rows)
    assert out['source']>.5 and n*out['wave']<3 and n*out['remainder']<5
    return out


def hidden():
    # Every fixed regular detector is orthogonal to an extra zero mode.
    # Its normalized real bump has integral one and self-pair 1/2.
    x,w = np.polynomial.legendre.leggauss(40)
    t = (x+1)*np.pi
    g = (1-np.cos(t))/P
    forward = (t-np.sin(t))/P
    a,b = (float(np.pi*np.dot(w*g,wave)) for wave in (forward,1-forward))
    assert max(abs(a-.5),abs(b-.5))<2.e-14
    f = np.zeros((1,len(j)))
    f[0,2:5] = np.array([-.5,1.,-.5])/P
    for sign in (-1,1):
        q = ordered(np.zeros(1),np.eye(1),f,sign).ravel()
        exact = (grid-np.sin(grid))/P
        assert max(abs(q-(exact if sign==1 else 1-exact)))<1.e-14
    return [a,b]


if __name__=='__main__':
    tests = [test(n) for n in [8,32,128,512,2048,8192]]
    for i in (0,1):
        series = [t['orders'][i]['propagated'] for t in tests]
        assert max(series[-2:])<.002 and min(series[:2])>.01
    record = json.dumps(dict(hidden=hidden(),tests=tests),indent=2,allow_nan=False)+'\n'
    (DATA/'local_propagation.json').write_text(record)
    print(record,end='')
