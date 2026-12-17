"""Compare every site separately with the loss from a 10/ms exponential."""
import argparse
from pathlib import Path
import numpy as np
from domains import SITES_USED, WIDTHS
from model import covariance, WIDTH
from ratio import joint
from response import S
from window import matrices


def check(store=None):
    rate = 10.e3  # per second
    ref = rate/(rate+S)
    print('Full-amplitude 10/ms reference',ref)
    print('wire width, site, direction, loss at 96, loss at 112, 112 with allowance, drift')
    print('columns: 101/100 <= 2/3 and <= 4/3')
    passed = np.ones(2, dtype=bool)
    worst = np.ones(2)
    change = np.zeros(2)
    for smear in WIDTHS:
        mat = matrices(smear, 15, WIDTH)
        for site in SITES_USED:
            # Apex partners coincide by reflection (also checked in domains.py).
            for direction in (1,-1) if site == 'chain' else (1,):
                if store is None:
                    b = covariance(site, smear, 96, 22, 64, domains=(direction,))
                else:
                    b = store[f'{smear}_96_{site}_{direction}']
                c = covariance(site, smear, 112, 26, 64, domains=(direction,))
                lo, hi = [np.array([joint(t, mat, cap)[0] for cap in (2/3,4/3)]) for t in (b,c)]
                drift = abs(lo/hi-1)
                print(smear, site, direction, lo, hi, .95*hi, drift)
                change = np.maximum(change,drift)
                worst = np.minimum(worst,.95*hi)
                passed &= (.95*hi>ref) & (drift<.02)
    print('worst loss with allowance and largest relative drift', worst, change)
    print('Registered exponential reference test', passed)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--load', type=Path, help='optional local tensors saved by ratio.py --save')
    path = parser.parse_args().load
    check(None if path is None else np.load(path, allow_pickle=False))
