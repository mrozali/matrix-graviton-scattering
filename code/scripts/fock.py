"""Independent relative-fermion check in the physical 2^8-state module.

We build the graviton tensors by rotating the Spin(8) invariant, without
assuming a formula for the action of a supercharge on a graviton. See the
surface and exchange calculation in the rank-three section. All matrix
arithmetic is integral. Factors of i and square roots are kept outside.
"""
from pathlib import Path
from itertools import combinations, combinations_with_replacement, permutations
import json
from flint import fmpz_mat
import numpy as np
import sympy as sp
from ward import clifford

DATA=Path(__file__).resolve().parents[1]/'data'
size=1<<8
idx=np.arange(size,dtype=np.int64)
population=np.array([int(i).bit_count() for i in idx],dtype=np.int64)
parity=1-2*(population%2)

def generators(g):
    # c_a = sqrt(2) theta_a. For the second eight, store c_a/i.
    C=np.zeros((16,size,size),np.int64)
    for a in range(8):
        mask=1<<a
        s=parity[idx&(mask-1)]
        C[a,idx^mask,idx]=s
        C[a+8,idx^mask,idx]=s*(1-2*((idx>>a)&1))
    # Sparse row action to avoid floating point products.
    src=np.argmax(abs(C),axis=2)
    val=C[np.arange(16)[:,None],idx,src]
    def act(a,f):
        return val[a,:,None]*f[src[a]]
    for a,b in combinations_with_replacement(range(16),2):
        assert np.array_equal(act(a,C[b])+act(b,C[a]),
            2*(a==b)*(1 if a<8 else -1)*np.eye(size,dtype=np.int64))
    # Store 4 T_ij, divided by i for a plane containing axis 9.
    T=np.zeros((9,9,size,size),np.int64)
    for i,j in combinations(range(9),2):
        A=g[i]@g[j]
        for a,b in zip(*np.nonzero(np.triu(A,1))):
            assert (int(a>=8)+int(b>=8))%2==int(j==8)
            T[i,j]+=A[a,b]*(-1 if a>=8 else 1)*act(a,C[b])
        T[j,i]=-T[i,j]
        assert np.array_equal(T[i,j].T,(1 if j==8 else -1)*T[i,j])
    return C,T

def tensors(T):
    # The transverse Casimir has a one-dimensional kernel in the full module.
    M=T[:8,:8].reshape(-1,size)
    matrix=(M.T@M)//2
    V,dim=fmpz_mat(matrix.tolist()).nullspace()
    assert dim==1
    V=sp.Matrix([int(V[i,0]) for i in range(size)])
    V=V/sp.gcd_list(list(V))
    A=np.array(list(V),dtype=np.int64)
    assert np.max(abs(A))<100
    assert np.all(M@A==0)
    assert np.array_equal(parity*A,A)
    # |i9> is imaginary, |ij> and |99> real. Common factor 32.
    Y=np.zeros((9,9,size),np.int64)
    Y[8,8]=32*A
    for i in range(8):
        Y[i,8]=Y[8,i]=4*(T[i,8]@A)
        for j in range(8):
            Y[i,j]=-(T[j,8]@Y[i,8])//4+(i==j)*Y[8,8]
    divisor=int(np.gcd.reduce(Y.ravel()))
    Y//=divisor
    assert np.max(abs(Y))<500
    assert np.array_equal(Y,Y.swapaxes(0,1)) and np.all(Y.trace(axis1=0,axis2=1)==0)
    assert not np.any(Y[:,:,parity<0])
    gram=Y.reshape(81,-1)@Y.reshape(81,-1).T
    normalization=2*int(Y[0,1]@Y[0,1])
    for i,j,k,l in np.ndindex(9,9,9,9):
        expected=9*((i==k and j==l)+(i==l and j==k))-2*(i==j and k==l)
        assert 18*gram[9*i+j,9*k+l]==normalization*expected
    # Check the whole representation, not only its weights and dimensions.
    for i,j in combinations(range(9),2):
        for a,b in combinations_with_replacement(range(9),2):
            lhs=T[i,j]@Y[a,b]
            if j==8 and ((a==8)^(b==8)):lhs=-lhs
            rhs=4*((a==j)*Y[i,b]-(a==i)*Y[j,b]+(b==j)*Y[a,i]-(b==i)*Y[a,j])
            assert np.array_equal(lhs,rhs)
    return Y,normalization

def charge(g,C,Y):
    # Check 11 Gamma(p) Y(p,p) = 2 p^2 sum_ab Gamma_a |ab> p_b,
    # coefficient by coefficient for every real charge. Test the factor, too.
    labels=list(combinations_with_replacement(range(9),3))
    target_count=0
    for alpha in range(16):
        mat=np.tensordot(g[:,alpha,:],C,axes=(1,0))
        # Each gamma_i row is a signed basis vector.
        assert np.all(abs(g[:,alpha,:]).sum(axis=1)==1)
        indices=np.argmax(abs(g[:,alpha,:]),axis=1)
        src=np.argmax(abs(mat),axis=2)
        val=mat[np.arange(9)[:,None],idx,src]
        def apply(i,a,b):
            imaginary=int(indices[i]>=8)+int((a==8)^(b==8))
            return (1 if imaginary<2 else -1)*val[i]*Y[a,b,src[i]]
        linear=[sum(apply(i,i,b) for i in range(9)) for b in range(9)]
        for label in labels:
            terms=set(permutations(label))
            phases={(int(indices[i]>=8)+int((a==8)^(b==8)))%2 for i,a,b in terms}
            assert len(phases)==1
            lhs=sum(apply(i,a,b) for i,a,b in terms)
            rhs=sum((linear[b] for i,a,b in terms if i==a),start=np.zeros(size,np.int64))
            assert np.array_equal(11*lhs,2*rhs)
            if np.any(lhs):target_count+=1
    assert target_count>0
    return dict(tested=16*len(labels),sensitive_to_prefactor=target_count)

def cross(Y,norm):
    # Ordered tensor basis |I,E>, where I lists the inner eight modes and E
    # the external eight. Interleaving them before the eight 2x2 rotations
    # requires the Koszul signs. Apply the inverse permutation on leaving.
    signs=np.ones((size,size),dtype=np.int64)
    for j in range(8):
        signs*=np.where(((idx[None,:]>>j)&1)>0,parity[idx[:,None]>>(j+1)],1)
    batches=[]
    for j in range(8):
        m=1<<j
        a,b=np.nonzero(((idx[:,None]&m)!=0)&((idx[None,:]&m)==0))
        batches.append(((a,b),(a^m,b^m)))
    # Apply 2^8 times the lift of the 120 degree Jacobi rotation. Track
    # coefficients of 1 and sqrt(3) separately. Suffix axis holds re/im.
    def rotate(f):
        A=f*signs[:,:,None]
        B=np.zeros_like(A)
        for u,v in batches:
            P,Q=2*A,2*B
            P[u],Q[u]=-A[u]-3*B[v],-B[u]-A[v]
            P[v],Q[v]=3*B[u]-A[v],A[u]-B[v]
            A,B=P,Q
        return A*signs[:,:,None],B*signs[:,:,None]
    # Full signed and ordinary character on an independent basis including
    # odd internal states. Diagonals are minors for the occupied positions.
    xor=population[idx[:,None]^idx[None,:]]
    diag=(-1)**xor*2**(8-xor)
    assert np.all(diag.sum(axis=1)==1)
    assert np.array_equal(diag@parity,3**8*parity)
    # z=e1+i e2, with no sqrt(2) here. Use the bilinear contraction on
    # the external leg, the Hermitian one on the inner leg. All tensor
    # entries are scaled by sqrt(norm). Homogeneity restores the normalized z.
    Z=np.stack([Y[0,0]-Y[1,1],2*Y[0,1]],axis=-1)
    Yrows=Y.reshape(81,size)
    unit=[(1,0),(0,1),(-1,0),(0,-1)]
    checked=0
    for a,b in combinations_with_replacement(range(9),2):
        wave=Y[a,b,:,None,None]*Z[None,:,:]
        A,B=rotate(wave)
        assert not np.any(B[:,parity>0])
        # Exact norm including the components of opposite parity.
        assert int((A*A+3*B*B).sum())==2**16*int((wave*wave).sum())
        assert int((A*B).sum())==0
        direct=Yrows@np.stack([A[:,:,0]@Z[:,0]-A[:,:,1]@Z[:,1],
                               A[:,:,0]@Z[:,1]+A[:,:,1]@Z[:,0]],axis=-1)
        for i,j in combinations_with_replacement(range(9),2):
            re,im=map(int,direct[9*i+j])
            # i for each tensor with one index 9. Phase arithmetic only
            # involves exact powers of i on small integers.
            phase=(int((a==8)^(b==8))-int((i==8)^(j==8)))%4
            value=[(re,im),(-im,re),(-re,-im),(im,-re)][phase]
            scale=81*norm**2 if max(i,j,a,b)<2 else 0
            expected=tuple(scale*c for c in unit[(a+b+i+j)%4])
            assert value==expected,(i,j,a,b,value,expected)
            checked+=1
    return dict(two_register_dimension=size**2,tensor_pairs=checked,
                ordinary_weight='1/256',signed_weight='6561/256',
                extreme_weight='81/256')

def main():
    g=clifford()
    C,T=generators(g)
    Y,norm=tensors(T)
    out=dict(tensor_norm=norm,largest_entry=int(np.max(abs(Y))),
             charge=charge(g,C,Y),crossed=cross(Y,norm))
    output=json.dumps(out,indent=2)
    (DATA/'fock.json').write_text(output+'\n')
    print(output)

if __name__=='__main__':
    main()
