"""Larger spatial boxes for parity.py, same hypotheses and accuracy threshold."""
from parity import one

if __name__ == '__main__':
    passed = True
    for s in (0., .3, .6):
        medium, _ = one(s, (72,16,64), 15)
        high, viable = one(s, (96,22,64), 15)
        change = abs(medium/high-1)
        print('relative shift', change)
        passed &= viable and change < .02 and .95*high > .02
    print('Registered spatial tail', 'PASS' if passed else 'FAIL')
