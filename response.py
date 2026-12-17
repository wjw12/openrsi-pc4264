"""Muon loss forms for the rate box and illustrative single-rate oxygen estimates."""
import numpy as np
from scipy.special import erfcx
from model import WIDTH
from window import local, matrices, extremum
from zhu import gamma_mu, gamma_o

S = 1.e6  # 1/s
LF = .004  # T
LOW, HIGH = 3.e-9, 15.e-9
MIN_MB = .6


def loss_forms(b, norm):
    """Numerator and homogenized denominator of the uniform loss bound."""
    total = b[0,0]+b[1,1]+b[2,2]
    top = b[0,0]+b[1,1]
    # Divide numerator and denominator by (gamma_mu * 1 mT)^2.
    a = S*(S+1/LOW + (gamma_mu*LF)**2/(S+1/HIGH))/(gamma_mu*.001)**2
    bottom = a*norm/MIN_MB + (1+2*S/(S+2/HIGH))*total
    return top, bottom


def loss(b, norm, tilt, odd=False):
    return extremum(*loss_forms(b, norm), tilt, odd=odd)[0]


def oxygen(b, norm, tilt, field, axis):
    """Separate conservative floors for R1, linewidth at a single site."""
    total = b[0,0]+b[1,1]+b[2,2]
    z = b[axis,axis]
    coeff = min(t/(1+(gamma_o*field*t)**2) for t in (LOW, HIGH))
    r1 = (total-z)*gamma_o**2*1e-6*coeff
    width = (.5*r1 + z*gamma_o**2*1e-6*LOW)/np.pi
    return [MIN_MB*extremum(a, norm, tilt)[0] for a in (r1, width)]


def table(smear, size, n, width=WIDTH):
    norm, peak, tilt = matrices(smear, n, width)
    b = local(smear, size, width)
    result = np.array([loss(b[site], norm, tilt) for site in ('chain', 'apex')])
    print('smear, box, order, profile FWHM', smear, size, n, width)
    print('loss chain and apex', *result)
    print('allow odd, loss chain and apex',
          *(loss(b[site], norm, tilt, odd=True) for site in ('chain','apex')))
    print('min 101/100 ratios even, allow odd',
          *(extremum(peak, norm, tilt, odd=odd)[0] for odd in (False, True)))
    for site in ('O2','O3','O4'):
        for field, axis in ((10., 2), (12., 0)):
            print(site, field, 'abc'[axis], 'R1 (/s), FWHM (Hz) floors',
                  *oxygen(b[site], norm, tilt, field, axis))
    return result


def muon_audit():
    # Approximate reads, arXiv:2008.00145v1 Figs. 2-4.
    for y, t, rms, tau, intercept in ((6.77, 95, .65, 16., 4.6), (6.77, 110, .74, 11.7, 4.2),
                                     (6.83, 93, .80, 9.1, 4.2), (6.83, 105, .87, 6.4, 3.5)):
        eq1 = 2*(gamma_mu*rms*.001)**2*tau*1e-12
        half = 1000/(gamma_mu*tau*1e-9)
        print('y,T, Fig.4 mT,ns, Eq.1/figure intercept (ms^-1), half field mT',
              y, t, rms, tau, eq1, intercept, half)
    for tau_ns in [3., 8., 15.]:
        hwhm = .6582119569/tau_ns  # micro-eV
        # Gaussian FWHM 1 meV, peak response normalized to 1
        fraction = erfcx(hwhm*np.sqrt(4*np.log(2))/1000)
        print('ns, HWHM (micro-eV), neutron acceptance', tau_ns, hwhm, fraction)


if __name__ == '__main__':
    muon_audit()
    passed = True
    for smear in (0., .3, .6):
        low = table(smear, (14,3,24), 7)
        high = table(smear, (26,5,48), 11)
        change = np.max(abs(low/high-1))
        print('max relative loss change', change)
        passed &= np.min(high)*.95 > .02 and change < .05
    print('Registered polarization loss', 'PASS' if passed else 'FAIL')
    print('Additional spatial sensitivities, thin')
    for profile in ((.01,.01,.56), (.022,.022,.67), (.016,.016,.30), (.016,.016,1.)):
        table(0., (19,4,32), 9, profile)
