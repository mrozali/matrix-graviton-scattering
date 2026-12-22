"""Real Spin(9) Clifford matrices used by the scattering checks."""
import numpy as np

def clifford():
    # Octonion multiplication with a cyclic Fano plane on 1,...,7.
    left=np.zeros((8,8,8),dtype=np.int64)
    left[0]=np.eye(8,dtype=np.int64)
    for i in range(1,8):
        left[i,i,0]=1
        left[i,0,i]=-1
        triple=[(i-1+t)%7+1 for t in (0,1,3)]
        for a,b,c in (triple[j:]+triple[:j] for j in range(3)):
            left[a,c,b],left[b,c,a]=1,-1
    g=np.zeros((9,16,16),dtype=np.int64)
    g[:8,:8,8:]=left
    g[:8,8:,:8]=left.transpose(0,2,1)
    g[8]=np.diag([1]*8+[-1]*8)
    for i in range(9):
        for j in range(9):
            assert np.array_equal(g[i]@g[j]+g[j]@g[i], 2*(i==j)*np.eye(16))
    return g
