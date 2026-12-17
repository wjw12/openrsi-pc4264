"""Independent site and domain estimates with arbitrary rates in the box."""
import numpy as np
from scipy.special import erfcx
from model import covariance, SITES, WIDTH
from window import matrices, extremum, trace
from response import LOW, loss_forms

ACCEPT = .9995
LOWER, UPPER = np.degrees(np.arctan(
    np.sqrt([ACCEPT, 1/ACCEPT])*np.tan(np.radians([22., 58.]))))
SITES_USED = ('chain', 'apex')
BOXES = ((72, 16, 64), (96, 22, 64))
WIDTHS = (0., .3, .6)


def partners():
    # x,y are reflected about zero and z about 1/2. Compare all tensor
    # entries, even the cross-parity entries omitted by the model.
    error = 0.
    for site in SITES_USED:
        base = covariance(site, .3, 4, 2, 32, domains=(1,))
        for bits in np.ndindex(2, 2, 2):
            signs = 1 - 2*np.array(bits)
            xyz = SITES[site]*signs + [0., 0., bits[2]]
            actual = covariance(xyz, .3, 4, 2, 32, domains=(signs[0]*signs[1],))
            mode = np.array([1, 1, signs[2], signs[2]])
            want = base*np.outer(signs, signs)[:, :, None, None]*np.outer(mode, mode)
            error = max(error, np.linalg.norm(actual-want)/np.linalg.norm(want))
    print('partner and orientation mapping residual', error)
    assert error < 1.e-9


def minimum(tensor, mat):
    norm, peak, tilt = mat
    top, bottom = loss_forms(tensor, norm)
    val, c, alpha, angle, _ = extremum(top, bottom, tilt, LOWER, UPPER, True)
    return val, trace(peak,c)/trace(norm,c), angle


def case(smear, box):
    mat = matrices(smear, 15, WIDTH)
    answer = []
    print('wire width and lattice box', smear, box)
    for site in SITES_USED:
        a,b = (covariance(site, smear, *box, domains=(d,)) for d in (1, -1))
        plus, minus, both = (minimum(t, mat) for t in (a,b,(a+b)/2))
        print(site,'+ / - / superposed (loss, 101/100, equal-time tilt)')
        for result in (plus, minus, both):
            print('   ', *result)
        if site == 'apex':
            assert abs(plus[0]-minus[0]) < 1.e-10
        answer.append([both[0], .5*(plus[0]+minus[0]), min(plus[0], minus[0])])
    return np.array(answer)


def thresholds(a):
    # Rows refer to chain and apical sites. No inference of actual populations.
    assert np.all(a[1]>a[0])
    return np.maximum(0., (.02/.95-a[0])/(a[1]-a[0]))


def check():
    accept_min = erfcx(.6582119569/(LOW*1.e9)*np.sqrt(4*np.log(2))/1000)
    assert accept_min >= ACCEPT
    print('min illustrated acceptance, widened angular limits', accept_min, LOWER, UPPER)
    partners()
    print('columns: superposed, equal orientations, arbitrary orientations and partners')
    passed = np.ones(3, dtype=bool)
    for smear in WIDTHS:
        mid, full = [case(smear, box) for box in BOXES]
        for which, data in (('medium',mid), ('large',full)):
            print(which,'sufficient apical fraction (strict)', thresholds(data))
        weights = np.array([.6,.4])
        losses = weights @ full
        shift = abs((weights @ mid)/losses-1)
        print('population loss, after allowance, relative shift')
        print(losses, losses*.95, shift)
        passed &= (losses*.95>.02) & (shift<.02)
    print('Registered static-domain and rate test', passed)


if __name__ == '__main__':
    check()
