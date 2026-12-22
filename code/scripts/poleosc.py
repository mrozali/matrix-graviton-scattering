"""Ordered second variation used by the oscillator check."""
import numpy as np
from tripleosc import Edge, gamma, cof, act2, acteven, eins, norm

def rawsecond(e, Y):
    # Insert epsilon*Y in the 2 x 2 block. The rows act on fast spin then
    # color, the columns on real transverse coordinates then color.
    w, c = e.r, e.nc
    g9 = gamma[8]
    I = np.eye(c)
    H = eins('ia,abc->ibc', Y, e.H[1:])
    K = e.J @ H
    L = sum(np.kron(g, h) for g, h in zip(gamma, H))
    N0 = np.kron(g9, I)
    D = np.kron(np.eye(16), H[8])
    N1 = (L-N0@D)/w
    N2 = (N0@(3*D@D-L@L)/2-L@D)/w**2
    assert norm(N2-N2.T) < 1.e-13
    assert norm(N0@N2+N2@N0+N1@N1) < 1.e-13
    J = np.kron(np.eye(16), e.J)
    P0 = (np.eye(16*c)-1j*J@N0)/2
    P1, P2 = (-.5j*J@M for M in (N1, N2))
    t0 = w*np.eye(8*c)
    t1 = np.kron(np.eye(8), H[8])
    U = np.vstack(H[:8])
    t2 = (np.kron(np.eye(8), U.T@U)/2-U@U.T)/w
    def tensor(a, b):
        return eins("ihs,iab->hsaib", a, b).reshape(16, 16*c, 8*c)
    p0 = tensor(gamma[:8], np.tile(I, (8, 1, 1)))
    p1 = tensor(np.tile(g9, (8, 1, 1)), -H[:8]/w)
    p2 = tensor(np.tile(g9, (8, 1, 1)), H[8]@H[:8]/w**2)
    # In tensor the second dimension of a is the input spin index.
    beta = -(gamma[:, None]@gamma[None, :8]).swapaxes(-2, -1)
    beta[np.arange(8), np.arange(8)] = 0
    contact = sum(tensor(beta[i], np.tile(K[i], (8, 1, 1))) for i in range(9))
    b0 = w*tensor(beta[8], np.tile(e.J, (8, 1, 1)))+1j*p0@t0
    b1 = contact+1j*(p0@t1+p1@t0)
    b2 = 1j*(p0@t2+p1@t1+p2@t0)
    # The two zeros mean that no wave normalization derivative is needed.
    assert norm(P0@b0)+norm(P0@b1+P1@b0) < 2.e-12
    coeff = P0@b2+P1@b1+P2@b0
    return eins("asm,vsajb,bjn->vmn", e.C, coeff.reshape(16, 16, c, 8, c), e.T)
