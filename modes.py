"""Finite-state test of the multi-rate stationary spin bound. SI units."""
import numpy as np
from response import S, LF, LOW, HIGH, gamma_mu


def direct(columns, nu, field):
    """Solve one conditional spin per telegraph state, with uniform initial law."""
    m = len(nu)
    state = np.arange(2**m)
    bits = 1 << np.arange(m)
    signs = 1. - 2*((state[:, None] & bits) != 0)
    q = -np.eye(len(state))*sum(nu)/2
    for i, bit in enumerate(bits):
        q[state, state ^ bit] = nu[i]/2
    omega = gamma_mu*(signs @ columns.T + [0., 0., field])
    # Scale by S so the solution is S times the Laplace transform.
    matrix = np.kron(np.eye(len(q))-q/S, np.eye(3))
    for i, (x,y,z) in enumerate(omega/S):
        a = slice(3*i, 3*i+3)
        matrix[a, a] -= np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])
    initial = np.tile([0., 0., 1.], len(state))
    spin = np.linalg.solve(matrix, initial)
    residual = np.linalg.norm(matrix @ spin-initial)/np.sqrt(len(state))
    return 1-spin[2::3].mean(), residual


def bounds(columns, nu, field):
    cov = columns @ columns.T
    r = np.trace(cov)
    k = gamma_mu**2*(r*np.eye(3)-cov)
    h = gamma_mu*field
    d = np.max(S+nu+h*h/(S+nu)) + 2*gamma_mu**2*r/(S+2*nu.min())
    precise = (k @ np.linalg.inv(S*d*np.eye(3)+k))[2,2]
    scalar = k[2,2]/(S*d+gamma_mu**2*r)
    uniform = S + 1/LOW + h*h/(S+1/HIGH) + 2*gamma_mu**2*r/(S+2/HIGH)
    box = k[2,2]/(S*uniform+gamma_mu**2*r)
    upper = k[2,2]/(S*(S+nu.min())+k[2,2])
    return upper, precise, scalar, box


def check():
    rng = np.random.default_rng(4264)
    residual, analytic, violation = 0., 0., 0.
    count = 0
    for m in range(1, 7):
        for field in (0., LF, .1, .4):
            for strength in (.0001, .003, .03, .3):
                for kind in ('parallel', 'transverse', 'random'):
                    tau = np.linspace(LOW, HIGH, m)
                    if m > 2:
                        tau[1:-1] = rng.uniform(LOW, HIGH, m-2)
                    columns = rng.normal(size=(3, m))
                    if kind == 'parallel':
                        columns[:2] = 0.
                    if kind == 'transverse':
                        columns[1:] = 0.
                    columns *= strength/np.linalg.norm(columns)
                    actual, res = direct(columns, 1/tau, field)
                    upper, *lower = bounds(columns, 1/tau, field)
                    chain = [upper, actual, *lower, 0.]
                    violation = max(violation, max(np.diff(chain)))
                    residual = max(residual, res)
                    if kind == 'parallel':
                        analytic = max(analytic, abs(actual))
                    if m == 1 and kind == 'transverse':
                        x = S+1/tau[0]
                        w2 = (gamma_mu*strength)**2
                        exact = w2/(S*(x+(gamma_mu*field)**2/x)+w2)
                        analytic = max(analytic, abs(actual-exact))
                    count += int(m > 1)
                    if m == 5 and field == LF and kind == 'random':
                        print('5 modes, T, upper, direct, matrix, scalar, uniform',
                              strength, *chain[:-1])
    print('multi-rate checks, worst relative residual, analytic error, inequality violation')
    print(count, residual, analytic, violation)
    assert count >= 100 and max(residual, analytic, violation) < 1.e-10
    print('Registered telegraph comparison PASS')


if __name__ == '__main__':
    check()
