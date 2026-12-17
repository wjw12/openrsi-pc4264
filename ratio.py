"""Site-specific bounds with an additional upper limit on (101)/(100)."""
import argparse
from pathlib import Path
import numpy as np
from domains import BOXES, WIDTHS, ACCEPT, LOWER, UPPER, SITES_USED
from model import covariance, WIDTH
from window import matrices, trace, block, extremum
from response import loss_forms
from parity import mix


def joint(b, mat, cap, *, transverse=False):
    norm, peak, tilt = mat
    a, d = [block(x,True) for x in loss_forms(b, norm)]
    if transverse:
        d = block(norm,True)
        lower, upper, acceptance = 22., 58., 1.
    else:
        lower, upper, acceptance = LOWER, UPPER, ACCEPT
    ratio = block((cap/acceptance)*norm-peak, True)
    def solve(beta):
        return extremum(a-beta*ratio, d, tilt, lower, upper, True)

    beta = 0.
    value, cov, alpha, angle, slack = solve(beta)
    if trace(ratio,cov) < 0:
        lo, hi = 0., 1.
        left = cov
        for i in range(80):
            right = solve(hi)[1]
            if trace(ratio,right) >= 0:
                break
            hi *= 2
        else:
            raise ValueError('neutron ratio not bracketed')
        for i in range(60):
            t = (lo+hi)/2
            trial = solve(t)[1]
            if trace(ratio,trial) >= 0:
                hi, right = t, trial
            else:
                lo, left = t, trial
        beta = lo
        value, _, alpha, angle, slack = solve(beta)
        l, r = -trace(ratio,left), trace(ratio,right)
        cov = (r*left+l*right)/(l+r)

    # Reconstruct the dual inequality from its two multipliers.
    plane, vert = tilt
    theta, sign = (lower,1.) if abs(angle-lower)<abs(angle-upper) else (upper,-1.)
    angle_form = block(sign*(2*vert-np.tan(np.radians(theta))**2*plane), True)
    check = a - value*d - alpha*angle_form - beta*ratio
    ev = np.linalg.eigvalsh(check)[0]/np.linalg.norm(a)
    assert min(alpha,beta)>=0 and ev >= -1.e-7
    assert np.max(np.abs(cov[:2,2:])) < 1.e-10
    assert np.linalg.eigvalsh(cov)[0] >= -1.e-10
    assert abs(trace(d,cov)-1) < 1.e-7
    assert abs(trace(a,cov)-value) < 1.e-7*value
    test = trace(peak,cov)/trace(norm,cov)
    actual_angle = np.degrees(np.arctan(np.sqrt(2*trace(vert,cov)/trace(plane,cov))))
    assert test <= cap/acceptance+1.e-7
    assert lower-1.e-6 <= actual_angle <= upper+1.e-6
    if transverse:
        return cov
    return value, alpha, beta, ev, test, actual_angle


def one(smear, box, mat, store=None):
    result = []
    print('wire width, box', smear, box)
    for site in SITES_USED:
        rows = []
        for direction in (1,-1):
            # The apical minus direction has identical diagonal forms by y reflection.
            if site == 'apex' and direction == -1:
                continue
            b = covariance(site, smear, *box, domains=(direction,))
            if store is not None:
                store[f'{smear}_{box[0]}_{site}_{direction}'] = b
            pair = [joint(b, mat, cap) for cap in (2/3, 4/3)]
            for q in pair:
                print(site, direction, *q)
            rows.append([t[0] for t in pair])
        result.append(np.min(rows, axis=0))
    return np.array(result)


def check(save):
    print('Site, orientation, loss, tilt multiplier, ratio multiplier, scaled min slack, raw ratio, tilt')
    print('Ceilings 2/3 then 4/3, rows of summaries chain then apex')
    passed = np.ones(2, dtype=bool)
    store = {} if save else None
    for smear in WIDTHS:
        mat = matrices(smear, 15, WIDTH)
        assert mix(*mat) is not None
        mid, full = [one(smear, box, mat, store) for box in BOXES]
        print('medium and large, min by site (columns per ceiling)')
        print(mid, full)
        shift = abs(mid/full-1)
        print('after allowance, relative shift')
        print(full*.95, shift)
        passed &= np.all((full*.95>.02) & (shift<.02), axis=0)
        if save:
            np.savez(save, **store)
    print('Registered site-independent test', passed)


if __name__ == '__main__':
    args = argparse.ArgumentParser()
    args.add_argument('--save', type=Path, help='optional output of local tensor checks')
    check(args.parse_args().save)
