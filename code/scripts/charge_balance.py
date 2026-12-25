"""Check the density and orbit terms of Sec. S2.5 before spin projection.

Differentiate all columns of the Cartesian cofactor on a rotating slice.
The gauge contribution is computed separately in the adjoint representation.
This checks every spatial and color component of the Clifford row, including
the return through the moving plane. No assumption about an internal state.
"""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import det, inv
from binaryosc import colors

def trial(a,b,rng,commuting):
    _,fast,slow=colors(a,b)
    basis=np.concatenate((slow,fast))
    ns,nf=len(slow),len(fast)
    size=9*(ns+nf)
    # Infinitesimal color rotations acting on real Cartesian coefficients.
    K=-2*np.einsum('aij,bjk,cki->bac',basis,fast,basis,optimize=True).imag
    assert np.linalg.norm(K+K.swapaxes(1,2))<1e-13
    adj=np.array([np.kron(L,np.eye(9)) for L in K])
    e=np.eye(9)[8]
    d=9*ns
    h=d+nf*8

    def inverse(y):
        # All operations below extend analytically to complex step inputs.
        x=y[:9]
        R=np.sqrt(x@x)
        n=x/R
        base=(n+e)/(1+n[-1])
        frame=np.eye(9,8)-np.outer(base,n[:8])
        normal=y[d:].reshape(nf,8)
        W=normal@frame.T/np.sqrt(R)
        X=np.r_[y[:d],W.ravel()]
        # Coordinates y=(x, internal, t) with t=sqrt(R) W, unscaled
        # gauge angles. No inverse Schur formula enters the divergence.
        J=np.eye(size,dtype=y.dtype)
        J[d:,d:h]=np.kron(np.eye(nf),frame/np.sqrt(R))
        for i,dn in enumerate((np.eye(9)-np.outer(n,n))/R):
            db=(dn-base*dn[-1])/(1+n[-1])
            df=-np.outer(db,n[:8])-np.outer(base,dn[:8])
            dw=(normal@df.T)/np.sqrt(R)-n[i]*W/(2*R)
            J[d:,i]=dw.ravel()
        J[:,h:]=(adj@X).T
        return inv(J.T,check_finite=False),det(J,check_finite=False)

    # Neither the axis nor the long normals are at the chart origin.
    y=rng.normal(size=h)
    y[:9]=3.6*(e+.21*y[:9])
    y[9:d]*=.065
    y[d:]*=.16
    if commuting:
        for i,T in enumerate(slow[1:],1):
            if not np.allclose(T,np.diag(T.diagonal())):
                y[9*i:9*i+9]=0
    P,vol=inverse(y)
    step=1.e-19
    div=np.zeros(size)
    bare=np.zeros(size)
    for i in range(h):
        z=y.astype(complex)
        z[i]+=1j*step
        Q,v=inverse(z)
        div+=(v*Q[:,i]).imag/(step*vol)
        bare+=Q[:,i].imag/step
    # [B,G] in Cartesian Clifford coordinates, G=theta K theta/2.
    spin=-np.einsum('aij,ja->i',adj,P[:,h:])
    norm=np.linalg.norm
    scale=norm(spin)
    assert scale>.1
    error=norm(div-spin)/scale
    no_density=norm(bare-spin)/scale
    # j_* alone is the wrong density in the t frame.
    grad=np.zeros(h)
    grad[:9]=(4*nf)*y[:9]/(y[:9]@y[:9])
    no_dilation=norm(div+P[:,:h]@grad-spin)/scale
    flipped=norm(div+spin)/scale
    assert error<5e-12 and min(flipped,no_density,no_dilation)>.05
    return error,no_density,no_dilation,flipped

if __name__=='__main__':
    rng=np.random.default_rng(261217)
    tests=[trial(a,b,rng,flag) for a,b in ((1,1),(2,1),(3,1),(2,2))
           for flag in (True,False) for _ in range(2)]
    e=np.array(tests)
    report=dict(cases=len(tests),max_error=float(e[:,0].max()),
                omitted_density=float(e[:,1].min()),omitted_dilation=float(e[:,2].min()),
                reversed_generator=float(e[:,3].min()))
    print(report)
    (Path(__file__).resolve().parents[1]/'data'/'charge_balance.json').write_text(
        json.dumps(report,indent=2,allow_nan=False)+'\n')
