"""First large oscillator current on both legs of the (3,1) -> (2,2) test.

Exercise the actual left and right color actions, including all bilinear
cross terms in the two-pair channel. See Sec. 4.2 and Sec. S4.3 of the note.
No samples of the slow bound states are used.
"""
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
from binaryosc import colors
from tripleosc import Edge, gamma, cof, acteven, eins, norm
from poleosc import rawsecond


def make_bracket(t, slow):
    """Produce two Hermitian arrays with i[A,B]=t for each basis element."""
    if norm(np.diag(t)):
        steps = np.cumsum(np.diag(t).real)[:-1]
        assert steps.min() >= -1.e-14
        L = np.diag(np.sqrt(np.maximum(steps, 0.)/2), 1)
        A, B = L+L.T, 1j*(L-L.T)
    else:
        i, j = np.argwhere(abs(t)>0)[0]
        A = np.zeros_like(t)
        A[i,i], A[j,j] = .5, -.5
        B = np.zeros_like(t)
        B[i,j], B[j,i] = -1j*t[i,j], 1j*t[j,i]
    coeff = eins('lab,qba->lq', np.stack((A,B)), slow).real
    a, b = eins('lq,qab->lab', coeff, slow)
    assert norm(1j*(a@b-b@a)-t)<1.e-13
    return coeff


def check(n, m):
    w, fast, slow = colors(n,m)
    e = Edge(None, None, binary=(w*np.eye(9)[8], fast, slow))
    slow = slow[1:]
    H, K, T = e.H[1:], e.K[1:], e.T
    left = n*n-1
    multiplicity = np.array([m]*left+[n]*(m*m-1))
    q = len(slow)
    assert q == len(multiplicity)
    # Real colors. H acts on Z as AZ or -ZB. Verify the two metrics.
    assert norm(eins('aij,bji->ab', H, H)-2*np.diag(multiplicity))<2.e-13
    assert norm(eins('aij,bji->ab', K, H))<2.e-13
    for a,b in product(range(left),range(left,q)):
        assert norm(H[a]@H[b]-H[b]@H[a])<1.e-14
    U = np.stack([e.oscillator(*cof(v))[0] for v in np.eye(16)])
    # Derivative through the leading Yukawa state acts on either block.
    first = -.5j/w*eins('asm,ist,qab,bin->qtmn',e.C,gamma[:8],K,T)
    residuals, yerr, zerr, normerr = [], [], [], []
    axial, gauss_checks = [], []
    for slot,gen in enumerate(slow):
        cols = make_bracket(gen,slow)
        for i,j in [(i,None) for i in range(9)]+list(combinations(range(9),2)):
            p = np.zeros(9)
            B = np.zeros((9,9))
            if j is None:
                p[i] = 1
                raw = 0
                spin = gamma[i]
            else:
                B[i,j], B[j,i] = 1, -1
                Y = np.zeros((9,q))
                Y[[i,j]] = cols
                raw = rawsecond(e,Y)
                spin = -gamma[i]@gamma[j]
            interior = -eins('smn,sv->vmn',first[slot],spin)
            gauss = eins('asm,sv,ab,bin,i->vmn',e.C,gamma[8],e.kappa[1+slot],T,p[:8])
            residual = raw+interior+gauss
            if j==8:
                axial.append((norm(raw),norm(interior),norm(residual)))
            if j is None and i<8:
                gauss_checks.append(norm(gauss))
            # Compare all 16 solutions of the fast equation to one and the
            # same state with boson and fermion quadratic coefficients.
            bos = -eins('ij,ajm,ab,bin->mn',B[:8,:8],T,K[slot],T)/w
            bos = bos-.5j*p[8]*eins('aim,ab,bin->mn',T,H[slot],T)/w
            fer = -.25j*eins('i,asm,ist,ab,btn->mn',
                             p[:8],e.C,gamma[8]@gamma[:8],H[slot],e.C)/w**2
            aa = U.swapaxes(-2,-1)@residual
            bb = U.conj()@residual.swapaxes(-2,-1)
            yerr.append(norm((aa+aa.swapaxes(-2,-1))/(2*w)+bos))
            zerr.append(norm((bb-bb.swapaxes(-2,-1))/(2*w)+fer))
            residuals.append(norm(residual+acteven(bos,fer,U)))
            n2 = np.sum(abs(residual)**2,axis=(1,2))
            normerr.append(np.max(abs(n2-(j!=8)*multiplicity[slot]/w**3)))
    # Every pair of color generators belonging to different blocks
    # and every ordered pair of transverse directions (including i=j).
    cross = []
    for l,r,i,j in product(range(left),range(left,q),range(9),range(9)):
        Y = np.zeros((9,q))
        Y[i,l],Y[j,r] = 1,1
        # Each pure term is zero on its own by the commuting vacuum.
        cross.append(norm(rawsecond(e,Y)))
    ax = np.array(axial)
    worst = list(map(float,[max(residuals),max(yerr),max(zerr),max(normerr)]))
    assert max(worst+[max(cross,default=0)])<3.e-12
    assert min(gauss_checks)>1 and ax[:,:2].min()>1 and ax[:,2].max()<1.e-12
    return dict(ranks=[n,m], charges=len(U), inputs=len(residuals),
                multiplicity=multiplicity.tolist(), errors=worst,
                omitted_gauss=float(min(gauss_checks)), omitted_internal=float(ax[:,0].min()),
                axial=len(axial), axial_error=float(ax[:,2].max()),
                mixed=len(cross), mixed_error=float(max(cross, default=0)))


if __name__=='__main__':
    out=[]
    for n,m in [(3,1),(2,2)]:
        out.append(check(n,m))
        print(out[-1], flush=True)
    target = Path(__file__).resolve().parents[1]/'data'/'mixedosc.json'
    target.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
