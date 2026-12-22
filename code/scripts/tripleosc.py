"""BFSS (2,1,1) separated centers. Explicit first correction to the fast line.

Use the fixed spectral slice in Eqs. (4.7)-(4.10) of the threshold-state
paper with e=9. A,B below denote gamma_i v and -gamma_i gamma_j v.
The mode count is exact for the order k^0 term of the scaled charge.
The comparison is in norm over all oscillator outputs and in normalized
Hilbert-Schmidt norm over the slow Clifford module. No fitting to a vertex.
"""
import json
from pathlib import Path
import numpy as np
from ward import clifford

gamma=clifford().astype(float)
norm=np.linalg.norm
eyes=np.eye(9)
eins=lambda expr,*args:np.einsum(expr,*args,optimize=True)
groups=(((0,2),(1,2)),((0,3),(1,3)),((2,3),))
def plane(i,j):
    a=np.zeros((4,4))
    a[i,j]=1/np.sqrt(2.)
    return [a+a.T,1j*(a-a.T)]
slow=np.array([np.diag([1,1,-1,-1])/2,np.diag([0,0,1,-1])/np.sqrt(2.),
               np.diag([1,-1,0,0])/np.sqrt(2.),*plane(0,1)])
fast=[np.array([b for pair in g for b in plane(*pair)]) for g in groups]
basis=np.concatenate([slow,*fast])
assert norm(eins("aij,bji->ab",basis,basis)-np.eye(15))<1.e-13

def bracket(z,x,y):
    # The indices give <z,[x,y]> in the Hermitian Lie algebra.
    t=eins("aij,bjk,cki->abc",z,x,y)
    return -2*t.imag

def cof(v):
    a=gamma@v
    b=-(gamma@a.T).transpose(0,2,1)
    b[np.arange(9),np.arange(9)]=0.
    return a,b

def diag(x,y):
    return slow[0].diagonal().real[:,None]*x+slow[1].diagonal().real[:,None]*y

class Edge:
    def __init__(self,ci,idx,*,binary=None):
        if binary is None:
            i,j=groups[idx][0]
            d,normal,internal=ci[i]-ci[j],fast[idx],slow
        else:
            d,normal,internal=binary
        self.r=r=norm(d)
        self.n=n=d/r
        self.d=d
        self.g=normal
        nc=len(self.g)
        self.nc=nc
        self.m=m=nc*8
        self.J=J=np.kron(np.eye(nc//2),[[0.,-1.],[1.,0.]])
        self.K=K=bracket(self.g,internal,self.g).transpose(1,0,2)
        self.H=-J@K
        assert norm(self.H-self.H.transpose(0,2,1))<1.e-13
        self.inv=-J/d[-1]
        self.kappa=K@self.inv
        # Boson creation coefficients of t and p in the pulled-back vacuum.
        self.prec=r*(np.eye(8)-np.outer(n[:8],n[:8]))
        a,Q=np.linalg.eigh(self.prec)
        assert a.min()>.01
        self.T=np.kron(np.eye(nc), (Q/np.sqrt(2*a))@Q.T).reshape(nc,8,m)
        self.P=np.kron(np.eye(nc), (Q*np.sqrt(a/2))@Q.T).reshape(nc,8,m)
        # theta = C f^dagger + C-bar f. J rotates real to imaginary.
        gn=eins("i,ijk->jk",n,gamma)
        self.C=np.kron(np.eye(nc//2),np.vstack([np.eye(16),1j*gn])/np.sqrt(2)).reshape(nc,16,m)
        C=self.C.reshape(-1,m)
        assert norm(C.T@C)+norm(C.conj().T@C-np.eye(m))<1.e-12
        # Derivative of the real bosonic precision and of C C^dagger at
        # commuting blocks. All traceless retained directions are included.
        t=n[:8]
        dg=np.array([x*(np.eye(8)+np.outer(t,t))-np.outer(u,t)-np.outer(t,u)
                     for x,u in zip(n,eyes[:,:8])])
        self.BY=-eins('aik,qab,tij,bjl->tqkl',self.T,self.H,dg,self.T)
        self.FY=.5j*eins('ask,qab,tsu,bul->tqkl',self.C,K,(gamma-n[:,None,None]*gn)/r,self.C)
        assert norm(self.FY+self.FY.swapaxes(-2,-1))<1.e-11

    def oscillator(self,a,b):
        # Return U in f a^dagger U + adjoint.
        t,p,c=self.T,self.P,self.C
        x=1j*eins('is,aij->asj',a[:8]-(self.n[:8]/self.n[-1])[:,None]*a[-1],p)
        x+=eins('i,ijs,ab,bjk->ask',self.d,b[:,:8],self.J,t)
        bad=eins('asc,asj->cj',c,x)
        return eins('asc,asj->cj',c.conj(),x),norm(bad)


    def delta(self,a,b):
        # Coefficient of f^dag a^dag in a single slow derivative of E.
        s=a[-1]
        # d(K_e^-1 K_i) = H_q (delta_ij - n_i/n_e delta_ej)/d_e.
        L=eyes[:,:8].copy()
        L[-1]=-self.n[:8]/self.n[-1]
        out=-1j*eins('asm,s,qab,ij,bjk->iqmk',self.C,s,self.H,L,self.P)/self.d[-1]
        out+=eins('asm,ijs,qab,bjk->iqmk',self.C,b[:,:8],self.K,self.T)
        return out

    def rows(self,a,b):
        # Coefficient arrays B,F multiply two creators with prefactor 1/2.
        # The extra index q,s is a single slow Majorana, kept on the right.
        B=-1j*eins('is,iqmn->qsmn',a,self.BY)
        F=-1j*eins('is,iqmn->qsmn',a,self.FY)
        # <q,[t_i,t_j]> = -K_q[a,b] t_ia t_jb.
        comm=-eins('ijs,qab,aim,bjn->qsmn',b[:8,:8],self.K,self.T,self.T)
        # Both mixed orders of theta ad(w) theta are already included.
        outer=eins('asm,s->am',self.C,a[-1])
        gauge=-1j*eins('am,qba,bsn->qsmn',outer,self.kappa,self.C)
        gauge=gauge-gauge.swapaxes(-2,-1)
        vacuum=-1j*eins('am,qba,bsm->qs',outer.conj(),self.kappa,self.C)
        density=.5j*eins('qaa,s->qs',self.kappa,a[-1])
        return B,F,comm,gauge,vacuum,density

def act2(Y,U):
    # E on one f and one b.
    A=U.T@Y
    F=U.conj()@Y.swapaxes(-2,-1)
    return A+A.swapaxes(-2,-1),F-F.swapaxes(-2,-1)

def acteven(B,F,U):
    return U.conj()@B-F@U


def triangle(edges,a,b):
    # At this order the pure fast terms contain one particle for each of
    # the three pairs of blocks. For a given pair the particle is either a
    # fermion or a boson. The bit mask records the fermions in block order.
    parts=[{}, {}, {}]
    for i in range(3):
        axes=[i,(i+1)%3,(i+2)%3]
        x,y,z=[edges[l] for l in axes]
        f=bracket(x.g,y.g,z.g)
        # <b,[w_A,c]> = f_dbc (K_e^-1)_dA.
        h=eins("dbc,da->abc",f,x.inv)
        C=eins('asm,s->am',x.C,a[-1])
        comm=eins('asm,ijs,abc,bin,cjl->mnl',x.C,b[:8,:8],f,y.T,z.T)
        orbit=1j*(eins('am,abc,bin,cil->mnl',C,h,y.T,z.P)-
                  eins('am,abc,bin,cil->mnl',C,h,y.P,z.T))
        spin=-1j*eins("am,abc,bsn,csl->mnl",C,h,y.C,z.C)
        order=np.argsort(axes)
        parts[0][1<<i]=comm.transpose(order)
        parts[1][1<<i]=orbit.transpose(order)
        # A cyclic rotation of three fermionic creators has sign plus.
        parts[2][7]=parts[2].get(7,0)+spin.transpose(order)
    return parts

def add(*parts):
    out={}
    for p in parts:
        for k,w in p.items():
            out[k]=out.get(k,0)+w
    return out

def times(p,r):
    return {k:r*w for k,w in p.items()}

def size(p):
    return float(np.sqrt(sum(norm(w)**2 for w in p.values())))

def act3(vec,blocks):
    ans={}
    for mask,w in vec.items():
        for i,u in enumerate(blocks):
            sign=(-1)**(mask%int(1<<i)).bit_count()
            newmask=mask^(1<<i)
            q=u.T if mask&(1<<i) else u.conj()
            x=np.moveaxis(np.tensordot(q,w,axes=(1,i)),0,i)
            ans[newmask]=ans.get(newmask,0)+sign*x
    return ans


def configuration(x,y):
    E=[Edge(diag(x,y),i) for i in range(3)]
    masses=[float(e.r) for e in E]
    maxima={}
    def check(label,val):
        maxima[label]=max(maxima.get(label,0.),float(val))
    for j in range(16):
        a,b=cof(np.eye(16)[j])
        U=[]
        total=0.
        density=np.zeros((5,16),complex)
        im=0.
        retention=0.
        mix2=0.
        for e in E:
            u,bad=e.oscillator(a,b)
            U.append(u)
            check('creation',bad)
            check('line_derivative',norm(acteven(e.BY,e.FY,u)+e.delta(a,b)))
            B,F,comm,gauge,vac,den=e.rows(a,b)
            check('vacuum',norm(vac+den))
            density+=den
            # Slow letters have norm squared 1/2. The tensor norm on a
            # pair of identical creators gives another factor of 1/2.
            X,Y=B+comm,F+gauge
            check('pair_symmetry',norm(X-X.swapaxes(-2,-1))+norm(Y+Y.swapaxes(-2,-1)))
            T=acteven(X,Y,u)/(2*e.r)
            if j==0:
                e.T0=T
            X1,Y1=act2(e.T0,u)
            check('pair_solution',norm(e.T0-T))
            check('pair_residual',np.hypot(norm(X1-X),norm(Y1-Y))/2)
            total+=(norm(X)**2+norm(Y)**2)/4
            mix2+=norm(T)**2/2.
            retention+=(norm(B[2:])**2+norm(F[2:])**2)/4
            im+=norm(vac.real)
        parts=triangle(E,a,b)
        A=add(*parts)
        T=times(act3(A,U),1/sum(masses))
        if j==0:
            T0=T
            diagnosis=dict(pair_norm=np.sqrt(total),triangle_norm=size(A),
                correction_norm=np.sqrt(mix2+size(T)**2),
                no_density=norm(density)/np.sqrt(2),no_internal_derivative=np.sqrt(retention),
                no_triangle_bracket=size(parts[0]),no_orbit_derivative=size(parts[1]),
                no_triangle_spin=size(parts[2]))
        check('triangle_solution',size(add(T,times(T0,-1))))
        check('triangle_residual',size(add(act3(T0,U),times(A,-1))))
        check('gauge_real_part',im)
        check('traceless_density',norm(density[2:]))
    assert max(maxima.values())<2.e-10
    assert min(diagnosis.values())>.01
    return dict(x=x.tolist(),y=y.tolist(),frequencies=masses,checks=maxima,
                omissions_and_norms=diagnosis)

def run():
    rng=np.random.default_rng(8842)
    x=1.4*eyes[8]+.17*rng.normal(size=9)
    y=.65*eyes[8]+.23*rng.normal(size=9)
    cases=[(eyes[-1],.4*eyes[-1]),(x,y),(x,-y),(3*x,3*y),
           (.6*eyes[-1]+.5*eyes[3],1.6*eyes[-1]+.3*eyes[1])]
    saved=[configuration(x,y) for x,y in cases]
    a,b,c=[d['omissions_and_norms'] for d in saved[1:4]]
    for key in a:
        power=1.5 if key=='correction_norm' else 1
        assert abs(b[key]-a[key])<1.e-10
        assert abs(c[key]*3**power-a[key])<1.e-10
    return dict(charges=16,retained_directions=27,bosons=80,fermions=80,configurations=saved)

if __name__=='__main__':
    result=run()
    raw=json.dumps(result,allow_nan=False,indent=2)+'\n'
    (Path(__file__).resolve().parents[1]/'data'/'tripleosc.json').write_text(raw)
    for c in result['configurations']:
        print(c['frequencies'],max(c['checks'].values()),c['omissions_and_norms'])
