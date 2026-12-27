"""Separate periodic-box integration and optical solvability test (numerical)."""

from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss


def trial(file, perturb=False):
    z = np.array(list(map(float, json.loads(Path(file).read_text()))))
    n = (len(z) - 1) // 2
    w = z[-1] + (0.001 if perturb else 0)
    d = 1 / 1024
    size = 96
    j = np.arange(-size // 2, size // 2)
    m = np.where(j % 2, 1 / w, 1.0)
    r = np.zeros(size)
    v = np.zeros(size)
    for a, x in enumerate(z[:n]):
        r[(j == a) | (j == -a - 1)] = x
        v[abs(j) == a] = z[n + a]

    def rhs(s, y):
        q, p = y.reshape(2, -1)
        force = q**2 + d * q
        return np.r_[np.roll(p, -1) - p, (force - np.roll(force, 1)) / m]

    sol = solve_ivp(
        rhs,
        (0, 2),
        np.r_[r, v],
        rtol=5e-14,
        atol=2e-16,
        method="DOP853",
        dense_output=True,
    )
    assert sol.success
    error = np.max(abs(sol.y[:, -1] - np.r_[np.roll(r, 2), np.roll(v, 2)]))
    t, weights = leggauss(112)
    t = t + 1
    X, V = sol.sol(t).reshape(2, size, -1)
    E = (m[:, None] * V * V / 2 + d * X**2 / 2 + X**3 / 3).sum(axis=0)
    P = m @ V

    def coupling(k):
        return w * np.exp(1j * k) + np.exp(-1j * k)

    k = brentq(lambda k: k * k - d * (1 + w + abs(coupling(k))), 0, 1, xtol=1e-15)
    F = (X**2 * np.exp(-1j * k * (j[:, None] - t[None, :]))) @ weights
    balance = abs(F[::2].sum() - coupling(k) / abs(coupling(k)) * F[1::2].sum())
    speed = 2 * w / (1 + w)
    area = abs(((1 - d * speed) * X - speed * X**2).sum(axis=0) @ weights)
    print(
        file,
        "perturbed",
        perturb,
        "shift, energy, momentum, optical, area",
        *(f"{y:.3g}" for y in [error, np.ptp(E), np.ptp(P), balance, area]),
    )
    if perturb:
        assert min(error, balance) > 1e-7
    else:
        assert max(error, np.ptp(E), np.ptp(P), balance, area) < 2e-11


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for f in ["case3.json", "case8.json", "case14.json"]:
        trial(f)
        trial(f, True)
