"""Physical frozen BFSS charge in a binary tube, in a real color frame.

Test the fast Gaussian by diagonalizing the *antisymmetric* matrix of
phase-space brackets. The leading line need not annihilate a second
charge away from commuting backgrounds. No slow-state data enter.
"""
import json
from pathlib import Path
import numpy as np
from ward import clifford

DATA = Path(__file__).resolve().parents[1] / "data"
gamma = clifford().astype(float)
spin = np.block([[np.eye(8), np.eye(8)], [np.eye(8), -np.eye(8)]])/np.sqrt(2)
norm = np.linalg.norm

def backgrounds(a, b, seed):
    rng = np.random.default_rng(seed)
    def draw(n):
        U = rng.normal(size=(9,n,n)) + 1j*rng.normal(size=(9,n,n))
        U += U.conj().transpose(0,2,1)
        return U - np.trace(U,axis1=1,axis2=2)[:,None,None]*np.eye(n)/n
    A,B = draw(a),draw(b)
    scale = np.hypot(norm(A),norm(B))
    return A/scale,B/scale

def realify(A):
    return np.block([[A.real,-A.imag],[A.imag,A.real]])

def colors(A,B,z):
    a,b = A.shape[1],B.shape[1]
    Y = np.array([np.kron(x,np.eye(b))-np.kron(np.eye(a),y.T) for x,y in zip(A,B)])
    H = z*Y
    H[-1] += np.eye(a*b)*np.sqrt((a+b)/(a*b))
    return np.stack([realify(1j*h) for h in H])

def charges(K, drop_orbit=False):
    # Index order on real vectors: spin or spatial, then real color.
    c = len(K[0])
    g = np.einsum('ivw,wh->ihv',gamma,spin)
    p = np.eye(c)[None,None,:,None,:]*g[:8].transpose(1,2,0)[:,:,None,:,None]
    if not drop_orbit:
        # Solve K_n p_n = -sum_I K_I p_I on the linear slice.
        p -= np.einsum('hv,iab->hvaib',g[8],np.linalg.inv(K[8])@K[:8])
    # -gamma_ij v (K_i t_j - K_j t_i) for i < j, with t_9=0.
    q = np.zeros_like(p)
    for j in range(8):
        for i in range(9):
            if i == j: continue
            q[:,:,:,j,:] -= np.einsum('hv,ab->hvab',(gamma[i]@gamma[j]@spin).T,K[i])
    return np.concatenate([q.reshape(16,16*c,8*c),p.reshape(16,16*c,8*c)],axis=-1)

def line(M):
    n = M.shape[0]//2
    J = np.block([[np.zeros((n,n)),np.eye(n)],[-np.eye(n),np.zeros((n,n))]])
    f = M@J@M.T
    d,U = np.linalg.eigh(1j*f)
    assert d[n] > .1 and norm(d+d[::-1]) < 1.e-12
    pos = U[:,n:]
    # P = <theta theta^t> and Z Z^dag = <z z^t>, z=(t,p).
    P = pos@pos.conj().T
    Z = np.linalg.solve(M,pos*np.sqrt(d[n:])[None,:])
    cov = Z@Z.conj().T
    assert norm(cov.imag-J/2) < 1.e-12
    assert norm(cov.real@J@cov.real-J/4) < 1.e-12
    assert norm(P@P-P) < 1.e-12
    return pos,Z,cov.real

def residuals(matrices,pos,Z):
    # Evaluate as a norm to avoid subtracting almost equal zero-point energies.
    return norm((pos.conj().T@matrices)@Z.conj(),axis=(1,2))

def size_comm(A,B):
    return float(np.hypot(*[norm(U[:,None]@U[None,:]-U[None,:]@U[:,None])/np.sqrt(2)
                            for U in (A,B)]))

def commuting(A,B,z):
    A,B = A*np.eye(A.shape[1]),B*np.eye(B.shape[1])
    K = colors(A,B,z)
    T = charges(K)
    f,Z,V = line(T[0])
    exact = float(max(residuals(T,f,Z)))
    bad = float(max(residuals(charges(K,True),f,Z)))
    # The pulled-back Gaussian has precision r(I-lambda_perp lambda_perp^t/r^2).
    n = len(K[0])//2
    roots = K[:,n:,:n].diagonal(axis1=1,axis2=2)
    W = np.zeros_like(V)
    for k in range(2*n):
        lam = roots[:,k%n]
        r = norm(lam)
        prec = r*np.eye(8)-np.outer(lam[:8],lam[:8])/r
        idx = k+2*n*np.arange(8)
        W[np.ix_(idx,idx)] = np.linalg.inv(prec)/2
        W[np.ix_(idx+16*n,idx+16*n)] = prec/2
    gap = float(norm(W-V))
    assert exact < 2.e-12 and bad > 1.e-3 and gap < 2.e-12
    return dict(max_charge=exact,wrong_momentum=bad,covariance_error=gap)

def trial(a,b,seed):
    A,B = backgrounds(a,b,seed)
    K0 = colors(A,B,0.)
    T = charges(K0)
    n = 8*len(K0[0])
    assert norm(T[0].T@T[0]-np.diag([(a+b)/(a*b)]*n+[1.]*n)) < 1.e-12
    s = size_comm(A,B)
    rows = []
    for z in [1/4,1/8,1/16,1/32,1/64,1/128,1/256,1/512,1/1024]:
        M = charges(colors(A,B,z))
        f,Z,_ = line(M[0])
        err = residuals(M,f,Z)
        assert err[0]<2.e-12
        rows.append(dict(z=z,commutator=s*z*z,chosen=float(err[0]),
                         other=float(max(err[1:])),ratio=float(max(err[1:])/(s*z*z))))
    slopes = np.log2([x['other']/y['other'] for x,y in zip(rows,rows[1:])])
    assert abs(slopes[-1]-2)<.01 and rows[0]['other']>.001
    return dict(ranks=[a,b],seed=seed,commuting=commuting(A,B,1/4),
                noncommuting=rows,last_slope=float(slopes[-1]))

if __name__ == "__main__":
    records = [trial(a,b,7211+10*a+b) for a,b in [(2,1),(3,1),(2,2)]]
    for r in records:
        print(r['ranks'],r['commuting'],r['noncommuting'][0],r['last_slope'])
    (DATA/'frozen.json').write_text(json.dumps(records,indent=2,allow_nan=False)+'\n')
