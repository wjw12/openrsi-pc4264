"""Bounds from the tilt and intensity for unknown current covariance."""
import numpy as np
from scipy.linalg import eigh
from model import folded, covariance, controls, WIDTH
from zhu import gamma_mu, gamma_o


def trace(a, b):
    return np.sum(a*b, axis=(-2, -1))


def block(a, odd):
    if not odd:
        return a[:2, :2]
    a = a.copy()
    a[:2, 2:] = a[2:, :2] = 0
    return a


def extremum(m, norm, channels, low=22., high=58., odd=False):
    """Minimize tr(m C) at unit intensity subject to an angular interval.

    Dual multipliers by monotone bisection on the active constraint. If
    two parities tie, mix the two limiting projectors to hit the angle.
    """
    m, norm, plane, vert = [block(a, odd) for a in (m, norm, *channels)]
    def ground(a):
        val, vec = eigh(a, norm)
        return val[0], np.outer(vec[:, 0], vec[:, 0])

    value, cov = ground(m)
    mult, d = 0., 0.*m
    for theta, sign in ((low, 1.), (high, -1.)):
        d = sign*(2*vert - np.tan(np.radians(theta))**2*plane)
        if trace(d, cov) >= 0:
            continue
        lo, hi = 0., 1.
        for _ in range(80):
            _, right = ground(m-hi*d)
            if trace(d, right) >= 0:
                break
            hi *= 2
        else:
            raise ValueError('angle not attainable')
        left = cov
        for _ in range(80):
            mid = .5*(lo+hi)
            _, trial = ground(m-mid*d)
            if trace(d, trial) < 0:
                lo, left = mid, trial
            else:
                hi, right = mid, trial
        mult = lo
        value, _ = ground(m-mult*d)
        gap1, gap2 = -trace(d, left), trace(d, right)
        cov = (gap2*left+gap1*right)/(gap1+gap2)
        break
    slack = m-mult*d-value*norm
    scale = max(np.linalg.norm(m), 1e-14)
    assert np.linalg.eigvalsh(slack)[0] >= -1e-7*scale
    assert abs(trace(norm, cov)-1) < 1e-7
    assert abs(trace(m, cov)-value) <= 1e-7*max(abs(value), 1e-8)
    assert np.linalg.eigvalsh(cov)[0] > -1e-10
    angle = np.degrees(np.arctan(np.sqrt(2*trace(vert, cov)/trace(plane, cov))))
    assert low-1e-6 <= angle <= high+1e-6
    full = np.zeros((4, 4))
    full[:len(cov), :len(cov)] = cov
    return value, full, mult, angle, slack


def matrices(s, n, width, kfactor=1., avg=False):
    params = dict(smear=s, n=n, width=width, kfactor=kfactor)
    norm = folded(0., **params)[1:].sum(0)
    peak = folded(1., **params)[1:].sum(0)
    xyz = folded(.25, **params, d7=True, d7_average=avg)
    return norm, peak, (xyz[0]+xyz[1], xyz[2])


def local(s, size, width):
    return {name: covariance(name, s, *size, width) for name in ('chain','apex','O4','O2','O3')}


def transverse(b, w=.4):
    return sum(p*(b[k][0,0]+b[k][1,1]) for k, p in [('chain', 1-w), ('apex', w)])


def rates(tensor, cov, tau=8e-9, h=12., axis=0, gamma=gamma_o):
    """Longitudinal relaxation rate /s and added Lorentzian FWHM in Hz."""
    var = trace(tensor, cov)*1e-6
    z = var[axis, axis]
    r1 = gamma**2*(np.trace(var)-z)*tau/(1+(gamma*h*tau)**2)
    return r1, (.5*r1 + gamma**2*z*tau)/np.pi


def summarize(label, cov, matrices_, b):
    norm, peak, (plane, vert) = matrices_
    angle = np.degrees(np.arctan(np.sqrt(2*trace(vert, cov)/trace(plane, cov))))
    print(label, 'covariance (mu_B^2)')
    print(cov)
    print('100,101 mb, apparent tilt deg, B_T mT',
          trace(norm, cov), trace(peak, cov), angle, np.sqrt(trace(transverse(b), cov)))
    # At fixed tau the initial slope of a sum of muon-site exponentials
    # is the population-weighted sum of the two Redfield rates.
    for site, value in b.items():
        print(site, 'rms components mT', np.sqrt(np.diag(trace(value, cov)).clip(min=0)))
        if site in ('chain','apex'):
            r = [rates(value, cov, h=h, axis=2, gamma=gamma_mu)[0]/1000
                 for h in (0., .1, .4)]
            print('  muon lambda (ms^-1) at 0,100,400 mT', *r)
        else:
            print('  O R1 (/s), extra width (Hz) at 12T ||a', *rates(value, cov))


def case(s, size, n, width=WIDTH, verbose=True):
    b = local(s, size, width)
    m = transverse(b)
    mat = matrices(s, n, width)
    norm, peak, tilt = mat
    v, cov, mult, angle, slack = extremum(m, norm, tilt)
    bt = np.sqrt(.6*v)
    r = rates(b['O4'], .6*cov)[0]
    print('width, size, n, minimum B_T (mT), O4 (/s)', s, size, n, bt, r)
    if verbose:
        print('muon mT², SF100, plane, vertical, dual multiplier, slack (even)')
        for a in (m[:2,:2], norm[:2,:2], tilt[0][:2,:2], tilt[1][:2,:2], mult, slack):
            print(a)
        planar = np.zeros((4,4))
        planar[0,0] = 1.2/norm[0,0]
        summarize('planar 1.2 mb', planar, mat, b)
        summarize('minimum, 0.6 mb', .6*cov, mat, b)
        central = extremum(m, norm, tilt, 40., 40.)[1]*1.2
        summarize('central tilt minimum, 1.2 mb', central, mat, b)
        for odd in (False, True):
            minv, witness, *_ = extremum(m, norm, tilt, odd=odd)
            maxv = -extremum(-m, norm, tilt, odd=odd)[0]
            print('odd allowed', odd, 'B interval (mT)', np.sqrt(.6*minv), np.sqrt(1.8*maxv))
            if odd:
                summarize('odd allowed, minimum 0.6 mb', .6*witness, mat, b)
        for w in (0., .2, .6, 1.):
            print('apex weight, minimum mT', w, np.sqrt(.6*extremum(transverse(b,w),norm,tilt)[0]))
        for k, avg in ((.25,False), (4.,False), (1.,True)):
            nc, _, tc = matrices(s, n, width, k, avg)
            print('kfactor, D7 average, min mT', k, avg, np.sqrt(.6*extremum(m,nc,tc)[0]))
    return np.array([bt, r])


def run():
    controls()
    passed = True
    for s in (0., .3, .6):
        start = case(s, (14, 3, 24), 7, verbose=False)
        final = case(s, (26, 5, 48), 11)
        change = abs(start/final-1)
        print('fractional changes', change)
        passed &= np.max(change) < .01 and final[0]*.98 > 1.5
    print('Registered mixture exclusion', 'PASS' if passed else 'FAIL')


if __name__ == '__main__':
    run()
