"""A neutron-only witness and full-visibility muon test with odd modes."""
import numpy as np
from model import covariance, WIDTH
from window import matrices, extremum, trace, summarize, rates
from response import loss


def mix(norm, peak, tilt):
    # Both endpoints have unit (100) and the nominal apparent tilt.
    kwargs = dict(low=40., high=40., odd=True)
    lo, a, *_ = extremum(peak, norm, tilt, **kwargs)
    neg_hi, b, *_ = extremum(-peak, norm, tilt, **kwargs)
    hi = -neg_hi
    print('101/100 range at 40 deg', lo, hi)
    if not lo <= 1/3 <= hi:
        return None
    # A trace-minimal example by interpolation between feasible
    # projectors is unnecessary. Any PSD witness suffices.
    c = 1.2*((hi-1/3)*a+(1/3-lo)*b)/(hi-lo)
    assert np.min(np.linalg.eigvalsh(c)) > -1e-10
    plane, vertical = tilt
    angle = np.degrees(np.arctan(np.sqrt(2*trace(vertical,c)/trace(plane,c))))
    out = np.array([trace(norm,c), trace(peak,c), angle])
    print('witness', out)
    assert np.max(abs(out-[1.2,.4,40.])) < 1e-6
    return c


def one(smear, size, n, verbose=False):
    norm, peak, tilt = mat = matrices(smear, n, WIDTH)
    b = {k: covariance(k, smear, *size) for k in ['chain','apex']}
    res = np.array([loss(x, norm, tilt, odd=True) for x in b.values()])
    pop = res@np.array([.6,.4])
    print('sigma, box, n, site losses, weighted', smear, size, n, res, pop)
    print('apex fraction sufficient for >2% after 5% allowance',
          np.clip((.02/.95-res[0])/(res[1]-res[0]), 0, 1))
    c = mix(norm, peak, tilt)
    if c is not None and verbose:
        for k in ('O4','O2','O3'):
            b[k] = covariance(k, smear, 26, 5, 48)
        summarize('odd and even witness', c, mat, b)
        for name in ('O2','O3','O4'):
            print(name,'illustrative R1, width at 10T || c',
                  *rates(b[name], c, h=10., axis=2))
    return pop, c is not None


if __name__ == '__main__':
    passed = True
    for s in (0.,.3,.6):
        base, _ = one(s, (26,5,48), 11)
        big, feasible = one(s, (40,8,64), 15, True)
        change = abs(base/big-1)
        print('relative shift', change)
        passed &= feasible and change < .02 and .95*big > .02
    print('Registered parity test', 'PASS' if passed else 'FAIL')
