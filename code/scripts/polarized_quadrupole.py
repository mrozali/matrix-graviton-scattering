"""Compare (6.2) with the three polarized exchanges in the 256-state module.

Use unit external momentum and divide by g_F g_I^*. The angular measure
has total mass one. No trace or supersymmetry reduction of either exchange.
Run with OPENBLAS_NUM_THREADS=1 python -B code/scripts/polarized_quadrupole.py.
"""
import numpy as np
from scipy.linalg import expm
from scipy.special import roots_jacobi
from fock import clifford, generators, tensors, charge, idx, parity, population


def module():
    gamma = clifford()
    fermions, spin = generators(gamma)
    y, norm = tensors(spin)
    print('Supercharge acting on the vertex:', charge(gamma, fermions, y))
    # The first two axes give real matrices in this Clifford convention.
    basis = y[[0,0,1],[0,1,1]]/np.sqrt(norm)
    return basis, -spin[0,1]/4


def rotation(basis, r):
    """Contract the Jacobi rotation with the three internal tensors on each leg."""
    d = np.sqrt(1-r*r)
    # Interleave the eight external modes with the eight internal ones.
    sign = np.ones((256,256), dtype=int)
    for j in range(8):
        sign *= np.where((idx[:,None] >> j) & 1, parity[idx[None,:] >> (j+1)], 1)
    out = np.zeros((3,3,256,256))
    active = np.flatnonzero(np.any(basis, axis=0))
    for a in active:
        for b in active:
            # At each site only single occupation rotates. On sites where
            # the internal bit changes, the external bit changes oppositely.
            mask = a ^ b
            e = idx[(idx & mask) == (b & mask)]
            f = e ^ mask
            amp = sign[a,e]*sign[b,f]*parity[b & mask]*d**population[mask]
            amp *= r**population[(e ^ a) & ~mask]
            out[:,:,f,e] += np.outer(basis[:,b],basis[:,a])[:,:,None]*amp
    return out.reshape(9,-1)


def tensor(v):
    u, w = v
    return np.array([u*u, 2*u*w, w*w])


def ghat(a,b):
    return 2*np.pi**2*(a+b)**.25*(a*b)**.75


def check(basis, generator, a,b,ap,bp):
    N = a+b
    assert a>ap>=bp>b and N==ap+bp
    nu = np.sqrt((1+int(a==b))*(1+int(ap==bp)))
    G = ghat(a,b)*ghat(ap,bp)/nu
    mu = (a*b/N)*(ap*bp/N)
    K = 8*np.pi**4*mu**1.75/nu/G
    A, beta = (a-b)*(ap-bp)/N**2, 4*np.sqrt(mu)/N
    np.testing.assert_allclose(16*K/beta**2, 2.)
    channels = []
    for j,r in [(ap,np.sqrt(ap*b/(a*bp))), (bp,-np.sqrt(bp*b/(a*ap)))]:
        d = np.sqrt(1-r*r)
        factor = -2*d**(-7)*ghat(j,a-j)*ghat(a-j,b)/(G*nu)
        channels.append((r,d,factor,rotation(basis,r)))

    def numerator(P,Q,channel):
        r,d,factor,rot = channel
        ki, kf = (Q-r*P)/d, (r*Q-P)/d
        # Continue momentum coefficients bilinearly, with a real tensor basis.
        con = np.outer(tensor(kf),tensor(ki)).ravel() @ rot
        return factor*con.reshape(256,256)

    # Check both matrix residues separately before testing their sum.
    # Only the leading rational functions are evaluated at complex angles.
    P = np.array([1.,0.])
    for channel, D in zip(channels,(a*bp,a*ap)):
        r = channel[0]
        angle = (np.pi if r<0 else 0.)+1j*np.log(abs(r))
        Q = np.array([np.cos(angle),np.sin(angle)])
        np.testing.assert_allclose(1+r*r-2*r*(P@Q),0.,atol=2e-14)
        residue = -K*N*N/(4*D)*expm(2*angle*generator)
        np.testing.assert_allclose(numerator(P,Q,channel),residue,rtol=3e-11,atol=3e-11)

    def exchange(P,Q):
        result = np.zeros((256,256))
        for channel in channels:
            r = channel[0]
            result += numerator(P,Q,channel)/(1+r*r-2*r*(P@Q))
        return result

    # Singlet matrix element, using the stabilizer of the incoming axis.
    x,wt = roots_jacobi(96,3,3)
    wt /= sum(wt)
    raw = np.sum(wt*(x*x-1/9)*(-K)/(1-(A+beta*x)**2))*9/8
    exc = 0.
    for c,w in zip(x,wt):
        Q = np.array([c,np.sqrt(1-c*c)])
        exc += w*9/8*(tensor(Q)@basis)@exchange(P,Q)@basis[0]
    print((a,b), '->', (ap,bp), 'singlet total, t+u, difference:',raw,exc,raw-exc)
    np.testing.assert_allclose(raw-exc,16/9,atol=3e-11,rtol=0)

    # Real-momentum check beyond the singlet, all polarizations. If only
    # a quadratic contact remains, it has |m_in|+|m_out| <= 2. Use a
    # two-angle grid. After clearing both angular denominators the maximum
    # frequency per leg is five, so 12 nodes per leg avoid aliasing.
    n = 12
    angles = np.arange(n)*2*np.pi/n
    vec = np.column_stack((np.cos(angles),np.sin(angles)))
    lifts = [expm(2*angle*generator) for angle in angles]
    residual = np.empty((n,n,256,256))
    for i,P in enumerate(vec):
        for j,Q in enumerate(vec):
            U = lifts[(j-i)%n]
            yp, yq = tensor(P)@basis, tensor(Q)@basis
            np.testing.assert_allclose(yq@U@yp, (P@Q)**2-1/9, atol=1.e-13)
            total = -K*U/(1-(A+beta*(P@Q))**2)
            residual[i,j] = total-exchange(P,Q)-2*np.outer(yq,yp)
    freq = np.abs(np.fft.fftfreq(n)*n)
    forbidden = (freq[:,None]+freq[None,:] > 2.1)
    error = 0.
    for i in range(0,256,16):
        modes = np.fft.fft2(residual[:,:,i:i+16],axes=(0,1))/n**2
        error = max(error,np.max(np.abs(modes[forbidden])))
    print('Largest forbidden Fourier coefficient:',error)
    assert error < 3e-11


if __name__ == '__main__':
    basis, generator = module()
    for ranks in [(4,1,3,2),(3,1,2,2),(5,2,4,3)]:
        check(basis,generator,*ranks)
