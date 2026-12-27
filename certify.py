"""Validated time-one map for the infinite alternating-mass chain."""

import sys
import json
from pathlib import Path
import numpy as np
from flint import arb, arb_mat, ctx

ctx.prec = 210
D = arb(1) / 1024
J = 14  # initial sites per coordinate in the finite block
K = 19  # tracked cells in the flow
P = 42
Q = 22
L = 16  # time steps
W = 4  # extra norm weight on tail
zero = arb(0)


def top(x):
    y = x.abs_upper()
    assert y.is_finite() and y.is_exact()
    return y


def bound(a):
    return max(top(x) for x in np.asarray(a).flat)


def rad(x):
    return arb(0, x.abs_upper())


def soften(a):
    return np.array([rad(u) for u in a])


def envelope(a, b, c):
    return np.array([max(top(x), top(y), top(z)) for x, y, z in zip(a, b, c)])


def initial(values):
    assert len(values) == 2 * J + 1
    dim = 2 * J + 3  # value, core derivatives, inverse mass derivative, tail direction
    X = np.full((2 * K + 1, dim), zero)
    Y = np.full((2 * K + 2, dim), zero)
    for j in range(J):
        for A, shift, k in [(X, 1, j), (Y, 0, j + J)]:
            for i in [K + j, K - j - shift]:
                A[i, 0] = values[k] * 2**j
                A[i, k + 1] = arb(1)
    for j in range(J, K):
        X[K + j, -1] = X[K - j - 1, -1] = rad(arb(1) / W)
        Y[K + j, -1] = Y[K - j, -1] = rad(arb(1) / W)
    Y[0, -1] = Y[2 * K, -1] = Y[-1, -1] = X[-1, -1] = rad(arb(1) / W)
    return X, Y


# State rows use the spatial weights 2^h. The last row encloses
# all omitted sites in the corresponding weights.
rindex = [max(j, -1 - j) for j in range(-K, K)] + [K]
vindex = [abs(j) for j in range(-K, K + 1)]
mult = np.array([arb(1) / 2**j for j in rindex])[:, None]
pos = np.array(
    [arb(2) ** (vindex[j] - rindex[j] if j < 2 * K else 0) for j in range(2 * K + 1)]
)[:, None]
neg = pos[::-1]

invneg = 1 / neg[1:]
invpos = 1 / pos[:-1]


def step(R, V, w):
    X, Y = [R], [V]
    a = np.array([w if j % 2 else arb(1) for j in vindex])[:, None]
    for n in range(P):
        q = arb(1) / (L * (n + 1))
        dim = R.shape[1] if n < Q else 1
        # G = D*X + X^2/2^h. Columns beyond 0 are first variations.
        g = zero * X[0][:, :dim]
        for j in range(n + 1):
            g += X[j][:, :1] * X[n - j][:, :dim]
        g[:, 1:] *= 2
        g = g * mult + D * X[n][:, :dim]
        if n < Q:
            # The exterior coefficient of the quadratic is <= 2^-K.
            # Exterior intervals are symmetric throughout.
            g[-1] = soften(g[-1])
        vnext = np.empty((2 * K + 2, dim), dtype=object)
        delta = pos * g - neg * np.roll(g, 1, axis=0)
        vnext[:-1] = a * delta
        if n < Q:
            vnext[:-1, -2] += np.array(
                [delta[j, 0] if vindex[j] % 2 else zero for j in range(2 * K + 1)]
            )
        vnext[-1] = soften(3 * w * soften(g[-1]))
        if n < Q:
            vnext[-1, -2] += 3 * rad(g[-1, 0])
        rnext = np.empty((2 * K + 1, dim), dtype=object)
        z = Y[n][:, :dim]
        rnext[:-1] = z[1:-1] * invneg - z[:-2] * invpos
        rnext[-1] = soften(
            envelope(z[0], z[-2], z[-1]) + np.array([x.abs_upper() / 2 for x in z[-1]])
        )
        X.append(rnext * q)
        Y.append(vnext * q)

    rx = [bound(x[:, 0]) for x in X]
    dx = [bound(x[:, 1:]) for x in X[: Q + 1]]

    def over(a, b, n):
        return sum(x * sum(b[max(0, n - i) :]) for i, x in enumerate(a))

    e = 4 * (1.5 * bound(Y[P][:, 0]) + 48 * (D * rx[P] + over(rx, rx, P))) / L
    e1 = (
        4
        * (
            1.5 * bound(Y[Q][:, 1:])
            + 48 * (D * dx[Q] + 2 * over(rx, dx, Q))
            + 3 * (D * sum(rx[Q:]) + over(rx, rx, Q))
            + 20 * e * (1 + sum(dx))
        )
        / L
    )
    assert sum(bound(x[:, :1] * mult) for x in X) + e < arb("1.30")
    assert sum(rx) + e < 7
    ans = []
    for vec, factor in [(X, 1), (Y, 12)]:
        U = sum(vec[: Q + 1])
        U[:, :1] += sum(vec[Q + 1 :])
        U[:, 0] += rad(e * factor)
        U[:, 1:] += rad(e1 * factor)
        ans.append(U)

    # Bound increments of the differentiated velocities in the outer region.
    def tail_inc(y):
        return max(
            sum(q.abs_upper() for q in row[1:]).upper()
            for i, row in enumerate(y)
            if abs(i - K) >= J
        )

    B = sum(tail_inc(y) for y in Y[1 : Q + 1]) + 12 * e1 * (2 * J + 2)
    return *ans, e, e1, B


def flow(z):
    R, V = initial(z)
    w = z[-1]
    assert 1 < w < 15.5
    total = zero
    for k in range(L):
        R, V, e, e1, B = step(R, V, w)
        total += B
    return R, V, total


def verify(z):
    R, V, B = flow(z)
    # Core equations in weighted coordinates.
    i = np.arange(J)
    f = np.vstack(
        [
            R[K + i + 2] / 4 - R[K - 1 - i],
            V[K + i + 2] / 4 - V[K - i],
            R[K + 1] / 2 - R[K],
        ]
    )
    A = arb_mat(f[:, 1:-1].tolist())
    n = 2 * J + 1
    pre = A.mid().inv().mid()
    identity = arb_mat([[int(j == k) for k in range(n)] for j in range(n)])
    residual = pre * arb_mat(f[:, :1].tolist())

    def rows(M):
        return [sum(x.abs_upper() for x in row).upper() for row in M.tolist()]

    defect = rows(identity - pre * A)
    tail = rows(pre * arb_mat(f[:, -1:].tolist()))
    outer = max(
        bound(R[[j for j, a in enumerate(rindex) if a >= J], 0]),
        bound(V[[j for j, a in enumerate(vindex + [K + 1]) if a >= J], 0]),
    )
    Y = max(max(rows(residual)), (6 * W * outer).upper())
    Z = max(
        max((x + y).upper() for x, y in zip(defect, tail)), (20 * W * B / 3).upper()
    )
    print(
        "pre norm, core defect, tail feed, increments",
        *(float(i) for i in [max(rows(pre)), max(defect), max(tail), B]),
    )
    print("Y, Z", float(Y), float(Z))
    assert max(rows(pre)) < 110 and max(defect) < arb("1e-11")
    assert max(tail) < arb("0.36") and B < arb("0.0195")
    assert Y < arb("1e-35"), "insufficient residual bound"
    assert Z < arb("0.52")
    rho = arb("1e-25")
    rate = Z + 110 * 96 * 20 * arb(36).exp() * rho
    assert rate < arb("0.53") and Y + rate * rho < rho
    assert z[0] - rho > arb("0.45")
    print("mass ratio in", 1 / (z[-1] + rad(rho)))
    return Y, Z, A, tail, pre


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for name in sys.argv[1:] or ["case3.json", "case8.json", "case14.json"]:
        z = [arb(t) for t in json.loads(Path(name).read_text())]
        verify(z)
