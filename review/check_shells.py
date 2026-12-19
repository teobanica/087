"""Theorem 3.3: the interval-overlap construction of balanced two-sphere
points, for rational t/s = a/b; checks that each color class is a matching,
that Q is diagonal with values s, t, and that eta is off the diagonal."""
from fractions import Fraction as Fr
import itertools
import numpy as np


def construct(a, b, N, s=1.0):
    t = s * a / b
    short = [(Fr(i), Fr(i + 1)) for i in range(a)]
    long_ = [(Fr(j * a, b), Fr((j + 1) * a, b)) for j in range(b)]
    overlaps = []
    for i, (x0, x1) in enumerate(short):
        for j, (y0, y1) in enumerate(long_):
            lo, hi = max(x0, y0), min(x1, y1)
            if hi > lo:
                overlaps.append((lo, i, a + j, hi - lo))
    overlaps.sort()
    n = a + b
    A = [np.zeros((n, n)) for _ in range(N)]
    for idx, (_, i, j, l) in enumerate(overlaps):
        col = idx % N
        if A[col][i].any() or A[col][j].any():
            return None            # two edges of the same color share a vertex
        A[col][i, j] = A[col][j, i] = np.sqrt(s * float(l))
    Q = sum(X @ X for X in A)
    expect = np.diag([s] * a + [t] * b)
    assert np.allclose(Q, expect)
    # eta is carried by the off-diagonal: each coordinate only joins short to long
    for X in A:
        assert not X[:a, :a].any() and not X[a:, a:].any()
    return True


ok_cases, bad_cases = [], []
for N in [2, 3, 4]:
    for a in range(2, 13):
        for b in range(1, a):
            from math import gcd
            if gcd(a, b) != 1:
                continue
            ratio = Fr(a, b)
            res = construct(a, b, N)
            covered = ratio <= N - 1 or ratio == N
            if covered:
                assert res, (a, b, N)
                ok_cases.append((a, b, N))
            elif res is None:
                bad_cases.append((a, b, N))
print("construction works in all %d covered cases" % len(ok_cases))
print("examples of uncovered ratios where the cyclic coloring fails:", bad_cases[:6])

# star example: s=1/2, t=1, p=2/3
A1 = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / np.sqrt(2)
A2 = np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]]) / np.sqrt(2)
Q = A1 @ A1 + A2 @ A2
E = sum(np.trace((Q @ X - X @ Q).T @ (Q @ X - X @ Q)) / 3 for X in (A1, A2))
print("star: Q =", np.diag(Q), " E =", E, "(claimed 1/6)")
