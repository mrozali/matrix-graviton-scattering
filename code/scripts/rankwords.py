"""Dimension-independent color words of the physical fast row at order 3/2.

Expand the unreduced charge and covariance in ordered noncommuting
matrices at a scalar gap of one. No statistical model for the slow state.
Test both complex structures, including all charge polarizations, then
check real and complex color metrics in concrete ranks. Sec. 4.2.
"""
from pathlib import Path
import json
import numpy as np
from ward import clifford
from binaryosc import colors
from tripleosc import bracket
import trimercharge

DATA=Path(__file__).resolve().parents[1]/'data'
g=np.array(clifford(),dtype=np.int64)
v=g[8]
I=np.eye(16,dtype=np.int64)


def ordered():
    # In the J=i*s sector the covariance is P=(1+s*sgn L)/2.
    # B is the raw coefficient of a transverse coordinate in the fast
    # action after removing i. We compute 4*P*B, clearing all halves.
    rows,miss,linear,axis=0,0,0,0
    for s in (1,-1):
        p0=I+s*v                  # 2P0
        for k in range(8):
            b0=g[k]-s*v@g[k]
            assert not (p0@b0).any()
            for i in range(9):
                p1=s*(g[i]-int(i==8)*v)   # 2P1
                def b1(j):
                    return (-s*(g[j]@g[k]-int(j==k)*I)
                            +int(j==8)*g[k]-int(j==k)*v)
                assert not (p0@b1(i)+p1@b0).any()
                linear+=1
                for j in range(9):
                    # Coefficient of H_i H_j, retaining both possible orders.
                    p2=s*(v@(3*int(i==j==8)*I-g[i]@g[j])-2*int(j==8)*g[i])
                    b2=(int(i==j<8)*g[k]-2*int(i<8 and j==k)*g[i]
                        +2*(int(i==8 and j==k)-int(j==8 and i==k))*v)
                    ans=p0@b2+2*p1@b1(j)+p2@b0
                    expect=np.zeros_like(ans)
                    if i!=j:
                        pair=g[i]@g[j]
                        expect=-p0@(pair@g[k] if max(i,j)<8 else g[k]@pair)
                    assert np.array_equal(ans,expect)
                    rows+=1
                    if i<j:
                        # Matter derivative through the first correction,
                        # in the row stripped of left gamma_9/(2 omega).
                        A=pair if j<8 else 0*I
                        B=pair if j==8 else 0*I
                        combined=-A@g[k]-g[k]@B+g[k]@(A+B)
                        target=2*(int(i==k)*g[j]-int(j==k)*g[i]) if j<8 else 0*I
                        assert np.array_equal(combined,target)
                        if j==8:
                            axis+=1
                            assert (g[k]@B).any() and not combined.any()
                    if (ans-2*p1@b1(j)-expect).any():
                        miss+=1
                # At nonzero transverse momentum one needs the Gauss row.
                assert np.array_equal(-g[k]@g[i]+2*int(k==i)*I,g[i]@g[k])
    assert rows==1296 and linear==144 and axis==128 and miss>0
    return dict(linear=linear,quadratic=rows,axis=axis,without_cross=miss)


def metric(a,b):
    # Compute the real normal color matrices, not a model for weights.
    omega,normal,slow=colors(a,b)
    J=np.kron(np.eye(a*b),[[0.,-1.],[1.,0.]])
    K=bracket(normal,slow,normal).transpose(1,0,2)
    H=-J@K
    left=a*a-1
    mult=np.array([b]*left+[a]*(b*b-1))
    def trace(x,y):
        return np.einsum('ijk,lkj->il',x,y)
    checks=[np.linalg.norm(H[0]-omega*np.eye(2*a*b)),
            np.linalg.norm(trace(H[1:],H[1:])-2*np.diag(mult)),
            np.linalg.norm(trace(K,H)),np.linalg.norm(H@J-J@H)]
    # The induced adjoint respects brackets including the minus right action.
    adj=bracket(slow,slow,slow)
    worst=0.
    for i,k in enumerate(K):
        diff=H[i]@H-H@H[i]
        rhs=-np.einsum('uv,vxy->uxy',adj[:,i,:].T,K,optimize=True)
        worst=max(worst,np.max(abs(diff-rhs)))
        if 0<i<=left:
            assert np.max(abs(diff[left+1:]),initial=0.)<1.e-13
    err=max(*checks,worst)
    assert err<1.e-11
    return dict(pair=[a,b],maximum=float(err),crosses=left*(b*b-1)*81)


if __name__=='__main__':
    words=ordered()
    print(words,flush=True)
    tests=[metric(a,b) for a,b in [(3,3),(6,1),(6,3),(5,5),(8,3)]]
    print(tests,flush=True)
    # The same finite bounds as for a single internal block, including
    # the first omitted order. The two-radius reduction is in the text.
    degrees=trimercharge.check(24)
    out=dict(words=words,colors=tests,count=degrees)
    (DATA/'rankwords.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
