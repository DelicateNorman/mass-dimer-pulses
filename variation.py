"""Numerical check of the derivative by complex-step variation on a larger ring."""

import json
from pathlib import Path
import runpy
import numpy as np
from scipy.integrate import solve_ivp


def direct(values):
    J = len(values) // 2
    n = 2 * J + 1
    sites = np.arange(-41, 41)
    h = np.maximum(sites, -1 - sites)
    weights = 2.0 ** np.r_[np.arange(J), np.arange(J), 0]
    eps = 1e-7
    z = values[:, None] + 1j * eps * np.eye(n) / weights[:, None]
    R = np.zeros((len(h), n), dtype=complex)
    V = R.copy()
    R[h < J] = z[h[h < J]]
    idx = abs(sites)
    V[idx < J] = z[J + idx[idx < J]]
    w = np.where((sites % 2)[:, None], z[-1], 1.0)

    def step(s, f):
        r, v = f.reshape(2, len(h), n)
        g = r * (1 / 1024 + r)
        return np.stack(
            [np.roll(v, -1, axis=0) - v, w * (g - np.roll(g, 1, axis=0))]
        ).ravel()

    flow = solve_ivp(
        step, [0, 1], np.stack([R, V]).ravel(), rtol=5e-14, atol=2e-24, method="DOP853"
    )
    assert flow.success
    r, v = flow.y[:, -1].reshape(2, len(h), n)
    a = 41
    k = np.arange(J)
    y = np.vstack(
        [r[a + k + 2] - r[a - 1 - k], v[a + k + 2] - v[a - k], r[a + 1] - r[a]]
    )
    return y.imag * weights[:, None] / eps


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    lib = runpy.run_path(str(Path(__file__).with_name("certify.py")))
    for name in ["case3.json", "case8.json", "case14.json"]:
        data = json.loads(Path(name).read_text())
        _, _, A, _, pre = lib["verify"]([lib["arb"](s) for s in data])
        ref = direct(np.array(list(map(float, data))))
        actual = np.array(A.mid().tolist(), dtype=float)
        delta = np.linalg.norm(actual - ref, np.inf)
        print("direct core derivative row norm discrepancy", delta, flush=True)
        assert delta < 1e-7
