"""Fermion reversal and the retained action on a connecting rectangle."""
import numpy as np
from ward import clifford
G=clifford().astype(float)

def root_test():
    # Reflection of the imaginary color, implemented in the original
    # real-color register. Test action on every occupation word in d.
    w=np.arange(65536)
    bits=(w[:,None]>>np.arange(16))&1
    parity=(-1)**(bits.cumsum(axis=1)-bits)
    def action(order):
        j=w.copy()
        val=np.ones_like(w)
        for a in reversed(order):
            val*=(2*bits[j,a]-1)*parity[j,a]  # drop -i, raised to 16
            j=j^(1<<a)
        assert np.all(j==65535-w)
        return val
    seq=[b for i in range(8) for b in (i,8+i)]
    signs=action(seq)
    assert np.all(signs==action(range(16)))
    assert signs[255]==signs[65280]==signs[0]==1
    # Coplanar half turn from +e9 to -e9 about each transverse direction.
    assert all(round(np.linalg.det(x[:8,8:]))==1 for x in G[:8])
    return dict(words=len(w),signs=signs[[0,255,65280]].tolist())

def rectangle(X,i,j):
    a,b=len(i),len(j)
    return np.array([np.kron(x[np.ix_(i,i)],np.eye(b))-np.kron(np.eye(a),x[np.ix_(j,j)].T) for x in X])
