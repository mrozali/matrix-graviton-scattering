"""Cartesian test of the charge in Sec. S2.5 and the tilt in Eq. (S3.10).

Use the full real SU(N) tangent map, with the off-block group parameter
in units of 1/R. Compare with the cotangent reduction on *all* derivative
and spin slots. The independent Taylor recursion uses only the Cartesian
matrix. Prescribed fields, no sampling and no bound-state input.
"""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm, svdvals
from binaryosc import colors

norm = np.linalg.norm

def check(a,b,rng,kind,rho):
    _,fast,slow=colors(a,b)
    m=len(fast)
    d=len(slow)*9
    h=d+8*m
    size=h+m
    Z=rng.normal(size=(len(slow),9))
    Z[0]=0
    if kind=='repeated':
        Z[:]=0
        if a==3:
            # The second Cartan generator has equal first two eigenvalues.
            Z[2]=rng.normal(size=9)
        elif a==2 and b==2:
            Z[1]=rng.normal(size=9)
    if norm(Z):
        Z/=norm(Z)
    t=rng.normal(size=(8,m))
    t/=norm(t)
    e9=np.eye(9)[-1]
    t9=np.vstack((t,np.zeros((1,m))))
    center=e9[:,None,None]*slow[0]
    internal=np.einsum('ai,ajk->ijk',Z,slow)
    transverse=np.einsum('ia,ajk->ijk',t9,fast)
    # ξ and transverse displacements in units of R, and gauge angles.
    # The normal frame is the minimal rotation taking e9 to n.
    def pack(Y):
        S=np.einsum('ijk,akj->ai',Y,slow).real
        T=np.einsum('ijk,akj->ia',Y,fast).real
        return np.r_[S.ravel(),T.ravel()]
    def cartesian(y,w,delta):
        slowvar=delta[:d].reshape(-1,9)
        n=e9+slowvar[0]
        n/=norm(n)
        frame=np.eye(9,8)-np.outer(n+e9,n[:8])/(1+n[8])
        normal=frame@(w*t+delta[d:h].reshape(8,m))
        X=center+y*internal+np.einsum('ai,ajk->ijk',slowvar,slow)
        X=X+np.einsum('ia,ajk->ijk',normal,fast)
        U=expm(1j*np.einsum('a,ajk->jk',delta[h:],fast))
        return pack(U@X@U.conj().T)
    def orbit(X):
        return np.array([pack(1j*(T@X-X@T)) for T in fast]).T
    # J=J0+s²J2+s³J3, s²=rho/R. We differentiate at the north pole.
    J0=np.eye(size)
    J0[:,h:]=orbit(center)
    J2=np.zeros_like(J0)
    J2[:,h:]=orbit(internal)
    J3=np.zeros_like(J0)
    J3[:,h:]=orbit(transverse)
    # Obtain the frame derivative by varying the sphere constraint.
    J3[h:,:9]=-t9.T
    A0=J0[h:,h:]
    assert norm(J3[:9,h:].T-A0.T@J3[h:,:9])<1e-13
    J3/=rho**1.5
    s=.34
    g=s**3/rho**1.5
    J=J0+s**2*J2+s**3*J3
    direction=rng.normal(size=size)
    direction/=norm(direction)
    step=.0002
    def diff(z):
        return (cartesian(s*s,g,z*direction)-cartesian(s*s,g,-z*direction))/(2*z)
    tangent=norm((4*diff(step)-diff(2*step))/3-J@direction)
    assert tangent < 2e-11
    # Schur inversion in the physical frame with an independent test
    # of its differentiated determinant on an internal and normal ray.
    A=J[h:,h:]
    B=J[d:h,h:]
    C=J[:d,h:]
    E=J[h:,:d]
    L=A-E@C
    inv=np.linalg.inv(J.T)
    unit=np.eye(size)
    ell=np.linalg.solve(L.T,unit[h:]-C.T@unit[:d]-B.T@unit[d:h])
    predicted=np.vstack((unit[:d]-E.T@ell,unit[d:h],ell))
    # Direct singular values check regularity as well as the orbit measure.
    sj,sl=svdvals(J),svdvals(L)
    assert min(sj[-1],sl[-1])>.6
    errs=[norm(inv-predicted),abs(np.log(sj).sum()-np.log(sl).sum())]
    for V in (J2,J3):
        reduced=V[h:,h:]-V[h:,:d]@C-E@V[:d,h:]
        errs.append(abs(np.trace(inv.T@V)-np.trace(np.linalg.solve(L,reduced))))
    # Inverse without a Schur reduction. Read off the full external metric.
    U0=np.linalg.inv(J0.T)
    coeff=[U0]
    for i in range(1,13):
        mtx=np.zeros_like(J)
        for n,K in [(2,J2),(3,J3)]:
            if i>=n:
                mtx-=K.T@coeff[i-n]
        coeff.append(U0@mtx)
    ext=[x[:,:9] for x in coeff]
    kinetic=sum(ext[i].T@ext[6-i] for i in range(7))*rho**3
    gram=t9@t9.T
    errs.extend([norm(kinetic-3*gram),norm(ext[3][h:]*rho**1.5-t9.T)])
    wrong=norm(kinetic-gram)
    assert wrong>.66
    # Exact tail of the inverse at the first uncancelled power from
    # multiplying the finite polynomial by the full tangent matrix.
    poly=sum(s**i*Cj for i,Cj in enumerate(coeff[:12]))
    rem=sum(s**(i+n-12)*(K.T@coeff[i]) for n,K in [(2,J2),(3,J3)]
            for i in range(12-n,12))
    errs.append(norm(poly-inv-s**12*inv@rem))
    assert np.all(np.isfinite(errs)) and max(errs)<5e-13
    return tangent,max(errs),wrong

if __name__=='__main__':
    rng=np.random.default_rng(17122026)
    cases=[]
    for a,b in ((1,1),(2,1),(3,1),(2,2)):
        for kind in ('repeated','general'):
            for radius in (1,8,64,1024):
                cases.append(check(a,b,rng,kind,radius))
    t,m,n=np.array(cases).T
    result=dict(cases=len(cases),tangent=float(max(t)),covectors=float(max(m)),
                without_return=float(min(n)))
    print(result)
    path=Path(__file__).resolve().parents[1]/'data'/'physical_slice.json'
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
