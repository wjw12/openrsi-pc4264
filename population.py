"""Stopping-fraction thresholds and a chain-only converse at the sensitivity edge."""
import argparse
from pathlib import Path
import numpy as np
from scipy.special import erfcx
from domains import BOXES, SITES_USED, WIDTHS, minimum
from model import covariance, WIDTH
from ratio import joint
from window import matrices, trace
from response import S, LOW, gamma_mu


def tests(store=None):
    def tensor(smear, box, site, direction):
        if store is not None:
            return store[f'{smear}_{box[0]}_{site}_{direction}']
        return covariance(site, smear, *box, domains=(direction,))

    # Each column is one set of constraints. Use the worse of the two
    # directions, including arbitrary weights of reflected partners.
    fractions = np.array([.24, .13, .16])
    passed = np.ones(3, dtype=bool)
    chain = []
    for smear in WIDTHS:
        mat = matrices(smear, 15, WIDTH)
        table = []
        for box in BOXES:
            sites = []
            for site in SITES_USED:
                rows = []
                for direction in (1,-1) if site == 'chain' else (1,):
                    b = tensor(smear, box, site, direction)
                    if site == 'chain' and smear == 0.:
                        chain.append(b)
                    rows.append([minimum(b, mat)[0], *[joint(b,mat,q)[0] for q in (2/3,4/3)]])
                sites.append(np.min(rows, axis=0))
            table.append(sites)
        medium, large = np.array(table)
        print('wire width',smear,'columns: no cap, 2/3, 4/3')
        for p in (fractions, np.ones(3)):
            pop = lambda b: (1-p)*b[0]+p*b[1]
            f = pop(large)
            drift = abs(pop(medium)/f-1)
            print('p, after allowance, relative drift', p, .95*f, drift)
            passed &= (.95*f>.02) & (drift<.02)
    print('Registered fraction test', passed)

    # Equal orientation power, or equiprobable reflected domains.
    mat = matrices(0., 15, WIDTH)
    norm, peak, (plane, vertical) = mat
    medium, large = [(a+b)/2 for a,b in zip(chain[::2],chain[1::2])]
    accept = erfcx(.6582119569/(LOW*1.e9)*np.sqrt(4*np.log(2))/1000)
    witness = joint(large, mat, 2/3, transverse=True)*.6/accept
    sf100, sf101 = accept*trace(norm,witness), accept*trace(peak,witness)
    tilt = np.degrees(np.arctan(np.sqrt(2*trace(vertical,witness)/trace(plane,witness))))
    print('all-chain covariance, mu_B squared')
    print(np.array2string(witness,precision=15))
    print('accepted 100, 101, tilt',sf100,sf101,tilt)
    assert np.linalg.eigvalsh(witness)[0]>-1e-10
    assert max(abs(sf100-.6), abs(tilt-22.), sf101/sf100-2/3) < 1.e-6

    def upper(b):
        transverse = trace(b[0,0]+b[1,1],witness)
        w2 = (gamma_mu*.001)**2*transverse
        bound = w2/(S*(S+1/LOW)+w2)
        print('transverse rms mT, loss upper, with allowance',np.sqrt(transverse),bound,1.05*bound)
        return bound
    a, b = map(upper, (medium,large))
    shift = abs(a/b-1)
    success = max(a,b)*1.05 < .02
    print('relative drift, original pair passes',shift,success and shift<.02)
    if shift >= .02:
        third = covariance('chain', 0.,112,26,64)
        c = upper(third)
        shift = abs(b/c-1)
        success &= c*1.05 < .02
        print('relative drift, enlarged pair', shift)
    print('Registered converse test', 'PASS' if success and shift<.02 else 'FAIL')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--load', type=Path, help='optional local tensors saved by ratio.py --save')
    path = parser.parse_args().load
    tests(None if path is None else np.load(path,allow_pickle=False))
