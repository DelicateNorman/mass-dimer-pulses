"""Generate trial data. No correctness claims here; use certify.py separately."""

import numpy as np
from flint import arb, ctx
from scipy.optimize._numdiff import approx_derivative
import json
from seed import approximate, shooting

ctx.prec = 200


def tight(z, steps=12, order=42):
    J = (len(z) - 1) // 2
    K = J + 5
    zero = arb(0)
    delta = arb(1) / 1024
    r = np.full(2 * K, zero)
    u = np.full(2 * K + 1, zero)
    r[K - J : K + J] = np.r_[z[J - 1 :: -1], z[:J]]
    u[K - J + 1 : K + J] = np.r_[z[2 * J - 1 : J : -1], z[J : 2 * J]]
    mu = np.array([z[-1] if i % 2 else arb(1) for i in range(-K, K + 1)])
    for _ in range(steps):
        X = [r]
        Y = [u]
        for p in range(order):
            q = arb(1) / (steps * (p + 1))
            g = X[p] * delta
            for j in range((p + 1) // 2):
                g += 2 * X[j] * X[p - j]
            if p % 2 == 0:
                g += X[p // 2] ** 2
            Y.append(np.diff(g, prepend=zero, append=zero) * mu * q)
            X.append(np.diff(Y[p]) * q)
        r = sum(X)
        u = sum(Y)
    k = np.arange(2, J + 2)
    return np.r_[r[K + k] - r[K + 1 - k], u[K + k] - u[K + 2 - k], r[K + 1] - r[K]]


def generate(w, J=14):
    z0 = approximate(w, J)
    A = approx_derivative(shooting, z0, args=(1 / 1024, 3e-13))
    C = np.array(
        [[arb(float(q)) for q in row] for row in np.linalg.inv(np.roll(A, -1, axis=0))]
    )
    z = np.array([arb(float(q)) for q in z0])
    for i in range(4):
        f = tight(z)
        print(w, i, max(float(v.abs_upper()) for v in f), flush=True)
        z = np.array([v.mid() for v in z - C @ f])
    return [v.str(52, radius=False) for v in z]


if __name__ == "__main__":
    for w in [3, 8, 14]:
        with open(f"case{w}.json", "w") as fp:
            json.dump(generate(w), fp, indent=1)
            fp.write("\n")
