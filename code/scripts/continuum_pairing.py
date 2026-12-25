"""Spectral checks of the ordered term in Sec. 5.3, Eq. (5.7), and Eq. (5.2).

Integrate over the two time triangles directly, in each charge eigenmode.
Tests signs and endpoint terms only. No input here models a BFSS continuum.
Run with the documented Python environment, -B -Werror, and one BLAS thread.
"""
from pathlib import Path
import json

import numpy as np
from numpy.polynomial.legendre import leggauss

DATA = Path(__file__).resolve().parents[1] / 'data'
SPECTRUM = (-17., -1., 0., 2., 13.)
TOL = 2.e-13


def test(n):
    x, w = leggauss(n)
    x, w = (1 + x) / 2, w / 2
    out = dict(order=n, pairing=0., endpoint=0., propagation=0.,
               wrong_sign=1.e6, missing_boundary=1.e6, missing_local=1.e6)

    def compare(key, actual, expected):
        err = np.max(np.abs(actual - expected))
        out[key] = max(out[key], float(err))

    def detect(key, actual, wrong):
        err = np.max(np.abs(actual - wrong))
        out[key] = min(out[key], float(err))

    def source(t):
        return (1.1 - .2j + (.7 + .9j)*t) * (1 + .4j*t*t)

    def v(t):
        return t*(1-t) * (.8 + .3j + (.2 - .7j)*t)

    def dv(t):
        return (1-2*t)*(.8 + .3j + (.2 - .7j)*t) + t*(1-t)*(.2 - .7j)

    for lam in SPECTRUM:
        for e in (-1, 1):
            # t is the observation time. The inner rule runs independently
            # over 0 < s < t or t < s < 1, always in increasing order.
            def ordered(t, f):
                t = t[:, None]
                a, b = (0., t) if e == 1 else (t, 1.)
                s = a + (b-a)*x
                return np.sum(w*(b-a)*np.exp(-1j*lam*(t-s))*f(s), axis=1)

            wave = ordered(x, source)
            ends = np.array([0., 1.])
            edge = ordered(ends, source)
            for offset in (0., 1.):
                # A nonzero offset deliberately violates the endpoint condition.
                h = v(x) + offset*(1.2j - .4*x)
                dh = dv(x) - .4*offset
                p = -lam*h + 1j*dh
                raw = -np.vdot(p, w*wave)
                surface = -1j*e*np.vdot(h, w*source(x))
                boundary = 1j*offset*np.vdot(1.2j - .4*ends, [-edge[0], edge[1]])
                if offset:
                    compare('endpoint', raw, surface+boundary)
                    detect('missing_boundary', raw, surface)
                else:
                    compare('pairing', raw, surface)
                    detect('wrong_sign', raw, -surface)
            # G = (D_k - i) V. Integrating by parts costs one time derivative.
            propagated = ordered(x, lambda t: (lam-1j)*v(t))
            bulk = 1j*ordered(x, lambda t: dv(t)-v(t))
            compare('propagation', propagated, bulk-1j*e*v(x))
            detect('missing_local', propagated, bulk)
    assert max(out[k] for k in ('pairing','endpoint','propagation')) < TOL
    assert min(out[k] for k in ('wrong_sign','missing_boundary','missing_local')) > .01
    return out


def resonance():
    # On [0,1] G=exp(-i lambda t) t(1-t), extended by zero.
    # The retarded integral at 1 has magnitude 1/6 at every frequency.
    # Thus small L1 norm of V alone cannot suffice. ||dV||_1 >= lambda ||V||_1.
    vals = []
    for lam in (10, 1000, 100000):
        a = 1 / (6*np.hypot(1., lam))
        vals.append(dict(frequency=lam, inverse_l1=float(a),
                         derivative_lower=float(lam*a), response=1/6))
    return vals


if __name__ == '__main__':
    result = dict(charge=SPECTRUM, rules=[test(n) for n in (32, 64)],
                  tol=TOL, resonant=resonance())
    text = json.dumps(result, indent=2, sort_keys=True)
    (DATA/'continuum_pairing.json').write_text(text+'\n')
    print(text)
