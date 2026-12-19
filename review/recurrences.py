"""Jacobi recurrences of the paper: Proposition 5.3 (one row) and
Proposition 6.1 (rectangle), and moments computed from them."""
from fractions import Fraction


def ratios(M, n):
    """r_0,...,r_n with r_0 = 0, r_{m+1} = 1/(M - r_m)."""
    r = [M * 0]
    for _ in range(n):
        r.append(1 / (M - r[-1]))
    return r


def row_coeffs(N, M, n):
    """E_m, F_m of Proposition 5.3 for m = 0..n."""
    r = ratios(M, n + 1)
    E, F = [], []
    for m in range(n + 1):
        u = r[m]
        E.append(u * (1 - N * u) / ((1 + u) * (2 - M * u)))
        F.append((N - u) / ((1 + u) * (M - 2 * u)))
    return E, F


def rect_coeffs(L, N, M, n):
    """E_k, F_k of Proposition 6.1."""
    r = ratios(M, n + 1)
    E, F = [], []
    for k in range(n + 1):
        v = r[k]
        E.append(v * (1 - L * v) * (1 - N * v) / ((1 - v * v) * (2 - M * v)))
        F.append((L - v) * (N - v) / ((1 - v * v) * (M - 2 * v)))
    return E, F


def jacobi_moments(alpha, beta, kmax):
    """Moments m_0..m_kmax of the measure with monic recurrence
    x P_m = P_{m+1} + alpha_m P_m + beta_m P_{m-1}  (beta_0 unused)."""
    n = len(alpha)
    zero = alpha[0] * 0
    v = [zero] * n
    v[0] = zero + 1
    out = [v[0]]
    for _ in range(kmax):
        w = [zero] * n
        for m in range(n):
            if v[m] == 0:
                continue
            # x P_m expansion acts on coefficient vectors in the P basis
            w[m] += alpha[m] * v[m]
            if m + 1 < n:
                w[m + 1] += v[m]
            if m >= 1:
                w[m - 1] += beta[m] * v[m]
        v = w
        out.append(v[0])
    return out


def row_moments(N, M, kmax):
    E, F = row_coeffs(N, M, kmax + 2)
    alpha = [E[m] + F[m] for m in range(len(E))]
    beta = [None] + [E[m] * F[m - 1] for m in range(1, len(E))]
    return jacobi_moments(alpha, beta, kmax)


def rect_moments(L, N, M, kmax):
    E, F = rect_coeffs(L, N, M, kmax + 2)
    alpha = [E[m] + F[m] for m in range(len(E))]
    beta = [None] + [E[m] * F[m - 1] for m in range(1, len(E))]
    return jacobi_moments(alpha, beta, kmax)
