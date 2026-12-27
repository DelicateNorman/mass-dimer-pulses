import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root


def shooting(z, delta=0.01, rtol=3e-11):
    n = (len(z) - 3) // 2
    b = n + 10
    weight = z[-1]
    j = np.arange(-b, b + 1)
    r, u = z[:-1].reshape(2, n + 1)
    Y = np.zeros((2, len(j)))
    Y[0, b - n - 1 : b + n + 1] = np.r_[r[::-1], r]
    Y[1, b - n : b + n + 1] = np.r_[u[:0:-1], u]
    mass = np.where(j % 2, weight, 1)

    def f(t, y):
        r, u = y.reshape(2, -1)
        g = r * (r + delta)
        return np.r_[np.diff(u, append=0), np.diff(g, prepend=0) * mass]

    sol = solve_ivp(f, [0, 1], Y.ravel(), rtol=rtol, atol=rtol / 50, method="DOP853")
    assert sol.success
    x, u = sol.y[:, -1].reshape(2, -1)
    k = np.arange(1, n + 3)
    return np.r_[x[b + k] - x[b + 1 - k], u[b + k[1:]] - u[b + 2 - k[1:]]]


def guess(n, w, amp, wide):
    x = np.arange(n + 1)
    return np.r_[
        amp * np.exp(-(((x + 0.5) / wide) ** 2)), -amp * np.exp(-((x / wide) ** 2)), w
    ]


def approximate(w, J=14):
    de = 1 / 1024
    y = np.zeros(2 * J + 1)
    y[:4], y[J : J + 3], y[-1] = {
        3: ([0.65, 0.537, 0.0117, 0.00001], [-0.797, -1.02, -0.064], 3.024),
        8: ([0.472, 0.594, 0.031, 0.0002], [-0.855, -0.537, -0.123], 8.375),
        14: ([0.517, 0.512, 0.0418, 0.00078], [-0.845, -0.257, -0.133], 14.645),
    }[w]
    sol = root(shooting, y, args=(de, 2e-11))
    assert sol.success
    return sol.x
