"""Section 9: Theorem 9.1 (conditional expectations of the orthogonal
polynomials), Corollary 9.2 (conditional variance) and Proposition 9.3
(Bryc-Wesolowski transition kernels)."""
from fractions import Fraction as Fr
import itertools
import mpmath as mp
import sympy as sp
from freeortho import row_integral
from recurrences import row_coeffs, ratios


def poly_P(N, M, mmax):
    """coefficient lists (in powers of Q) of the monic P_0..P_mmax of Proposition 5.3"""
    E, F = row_coeffs(N, M, mmax + 1)
    P = [[Fr(1)], [-(E[0] + F[0]), Fr(1)]]
    for m in range(1, mmax):
        a, b = E[m] + F[m], E[m] * F[m - 1]
        nxt = [Fr(0)] * (m + 2)
        for i, c in enumerate(P[m]):
            nxt[i + 1] += c
            nxt[i] -= a * c
        for i, c in enumerate(P[m - 1]):
            nxt[i] -= b * c
        P.append(nxt)
    return P


def h_Qpow_word(d, l, word, M):
    """h(Q_l^d x_{w_1}...x_{w_p}) on the free sphere in M coordinates"""
    n = 2 * d + len(word)
    if n % 2:
        return Fr(0)
    pairs = [(2 * a, 2 * a + 1) for a in range(d)]
    ranges = [frozenset(range(l))] * (2 * d) + [frozenset([w]) for w in word]
    return row_integral(n, Fr(M), pairs, ranges)


def h_P_word(coeffs, l, word, M):
    return sum(c * h_Qpow_word(d, l, word, M) for d, c in enumerate(coeffs))


checked = 0
for (M, k, l, mmax, wlen) in [(4, 1, 2, 3, 4), (4, 1, 3, 2, 4), (5, 2, 3, 2, 4), (6, 2, 4, 2, 4), (5, 1, 4, 2, 2)]:
    u = ratios(Fr(M), mmax + 1)
    Pl = poly_P(Fr(l), Fr(M), mmax)
    Pk = poly_P(Fr(k), Fr(M), mmax)
    for m in range(1, mmax + 1):
        mult = Fr(1)
        for a in range(1, m + 1):
            mult *= (1 - l * u[a]) / (1 - k * u[a])
        for p in range(0, wlen + 1):
            for word in itertools.product(range(k), repeat=p):
                lhs = h_P_word(Pl[m], l, word, M)
                rhs = mult * h_P_word(Pk[m], k, word, M)
                assert lhs == rhs, (M, k, l, m, word, lhs, rhs)
                checked += 1
    print("Theorem 9.1 ok for M=%d k=%d l=%d, m<=%d, test words of length <=%d" % (M, k, l, mmax, wlen))
print("inner products checked:", checked)

# Corollary 9.2, symbolically
M, k, l, Q = sp.symbols('M k l Q', positive=True)
d, b = M - k, l - k
Dk = lambda n: (M - 2 * n) * (M - 2) / (M * (M**2 - 2))
Vk = lambda n: n * (M - n) / (M**2 * (M + 1))
a1 = (M - l) / (M - k)
c1 = a1 * (M**2 - l * M - 1) / (M**2 - k * M - 1)
Z = Q - k / M
var = (c1 - a1**2) * Z**2 + (a1 * Dk(l) - c1 * Dk(k)) * Z + Vk(l) - c1 * Vk(k)
claim = b * (d - b) / d**2 * (1 - Q) * (d - 1 + Q) / (M * d - 1)
print("Corollary 9.2 difference simplifies to:", sp.simplify(var - claim))
# D_k and V_k against the recurrence
for MM in [4, 5, 7]:
    for kk in range(1, MM):
        E, F = row_coeffs(Fr(kk), Fr(MM), 3)
        assert E[1] + F[1] - F[0] == Fr((MM - 2 * kk) * (MM - 2), MM * (MM * MM - 2))
        assert E[1] * F[0] == Fr(kk * (MM - kk), MM * MM * (MM + 1))
print("D_k, V_k ok")

# Proposition 9.3: Bryc-Wesolowski kernels act on orthogonal polynomials by the multiplier
mp.mp.dps = 30


def aw_monic(a, b, c, d, q, n):
    """monic recurrence y P_m = P_{m+1} + al_m P_m + be_m P_{m-1} for the normalized AW measure"""
    al, be = [], [None]
    A = []; C = []
    for m in range(n + 1):
        w = q**m
        e = a*b*c*d   # general DLMF 18.28 coefficients, no assumption on abcd
        Am = (1-a*b*w)*(1-a*c*w)*(1-a*d*w)*(1-e*w/q)/(a*(1-e*w*w/q)*(1-e*w*w))
        Cm = 0 if m == 0 else a*(1-w)*(1-b*c*w/q)*(1-b*d*w/q)*(1-c*d*w/q)/((1-e*w*w/q**2)*(1-e*w*w/q))
        A.append(Am); C.append(Cm)
        al.append(mp.re((a + 1/a - Am - Cm) / 2))
    for m in range(1, n + 1):
        be.append(mp.re(A[m-1] * C[m] / 4))
    return al, be


def moments(al, be, kmax):
    n = len(al)
    v = [mp.mpf(0)] * n; v[0] = mp.mpf(1); out = [v[0]]
    for _ in range(kmax):
        w = [mp.mpf(0)] * n
        for m in range(n):
            w[m] += al[m] * v[m]
            if m + 1 < n: w[m+1] += v[m]
            if m >= 1: w[m-1] += be[m] * v[m]
        v = w; out.append(v[0])
    return out


def Y_monic_polys(N, M, mmax):
    t = (M - mp.sqrt(M*M - 4)) / 2
    A = (N - t) / ((1 - t) * (M + 2)); B = t * (M - N - t) / ((1 - t) * (M + 2))
    E, F = row_coeffs(mp.mpf(N), mp.mpf(M), mmax + 1)
    s2 = 2 * mp.sqrt(A * B)
    al = [(E[m] + F[m] - A - B) / s2 for m in range(mmax + 1)]
    be = [None] + [E[m] * F[m-1] / s2**2 for m in range(1, mmax + 1)]
    P = [[mp.mpf(1)], [-al[0], mp.mpf(1)]]
    for m in range(1, mmax):
        nxt = [mp.mpf(0)] * (m + 2)
        for i, c in enumerate(P[m]):
            nxt[i+1] += c; nxt[i] -= al[m] * c
        for i, c in enumerate(P[m-1]):
            nxt[i] -= be[m] * c
        P.append(nxt)
    return P


def qpoch(x, q, m):
    out = mp.mpf(1)
    for j in range(m):
        out *= (1 - x * q**j)
    return out


worst = 0
for (M, k, l) in [(4, 1, 2), (4, 1, 3), (6, 2, 4), (7, 1, 5)]:
    M = mp.mpf(M)
    t = (M - mp.sqrt(M*M - 4)) / 2; q = t*t
    sk = (k - t) / (1 - k*t); sl = (l - t) / (1 - l*t)
    Pk = Y_monic_polys(k, M, 4); Pl = Y_monic_polys(l, M, 4)
    for x in [mp.mpf('-0.7'), mp.mpf('0.1'), mp.mpf('0.55')]:
        th = mp.acos(x)
        c = mp.sqrt(sk/sl) * mp.exp(1j*th); d = mp.conj(c)
        al, be = aw_monic(t*mp.sqrt(sl), -q*mp.sqrt(sl), c, d, q, 8)
        mom = moments(al, be, 6)
        for m in range(1, 5):
            lhs = sum(coef * mom[i] for i, coef in enumerate(Pl[m]))
            mult = (sk/sl)**(mp.mpf(m)/2) * qpoch(-t**3*sl, q, m) / qpoch(-t**3*sk, q, m)
            rhs = mult * sum(coef * x**i for i, coef in enumerate(Pk[m]))
            worst = max(worst, abs(lhs - rhs))
    print("Proposition 9.3 kernel identity checked for M,k,l =", (int(M), k, l))
print("worst discrepancy:", mp.nstr(worst, 3))
# times s_k s_{M-k} = 1/q
M = mp.mpf(7); t = (M - mp.sqrt(M*M-4))/2
print("s_k s_{M-k} q - 1:", [mp.nstr((k-t)/(1-k*t)*(7-k-t)/(1-(7-k)*t)*t*t - 1, 3) for k in range(1, 7)])
