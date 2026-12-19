"""Proposition 6.1 and Lemma 6.2: rectangle sums of O_M^+ squares versus
the recurrence, and free hypergeometric moments (S_D^+ Weingarten) versus
the recurrence continued to M = sqrt(D)."""
from fractions import Fraction as Fr
import mpmath as mp
from freeortho import full_integral, magic_moment
from recurrences import rect_moments

# Proposition 6.1 for integer M, L, N via the full O_M^+ Weingarten formula
for (M, L, N) in [(3, 1, 2), (3, 2, 2), (4, 2, 2), (4, 2, 3), (5, 2, 3), (5, 3, 3)]:
    rec = rect_moments(Fr(L), Fr(N), Fr(M), 4)
    for k in range(1, 5):
        n = 2*k
        pairs = [(2*a, 2*a+1) for a in range(k)]
        w = full_integral(n, Fr(M), pairs, [frozenset(range(L))]*n, pairs, [frozenset(range(N))]*n)
        assert w == rec[k], (M, L, N, k, w, rec[k])
    print("Prop 6.1 ok for M,L,N =", (M, L, N), "moments", rec[1:4])

# Lemma 6.2 for square D (exact) and non-square D (high precision)
for (D, m, p) in [(9, 3, 6), (16, 4, 8), (16, 2, 4)]:
    M = int(D**0.5)
    rec = rect_moments(Fr(m, M), Fr(p, M), Fr(M), 6)
    for k in range(1, 7):
        h = magic_moment(k, Fr(D), Fr(m), Fr(p))
        assert h == M**k * rec[k], (D, m, p, k)
    print("Lemma 6.2 exact ok for D,m,p =", (D, m, p))

mp.mp.dps = 40
for (D, m, p) in [(5, 2, 2), (7, 2, 3), (10, 3, 4), (11, 2, 5), (13, 4, 6)]:
    M = mp.sqrt(D)
    rec = rect_moments(m/M, p/M, M, 6)
    mx = 0
    for k in range(1, 7):
        h = magic_moment(k, Fr(D), Fr(m), Fr(p))
        mx = max(mx, abs(mp.mpf(h.numerator)/h.denominator - M**k*rec[k]))
    print("Lemma 6.2 D,m,p =", (D, m, p), "max error over k<=6:", mp.nstr(mx, 3))
# classical variance and first 3 moments
D, m, p = 10, 3, 4
mean = magic_moment(1, Fr(D), Fr(m), Fr(p)); m2 = magic_moment(2, Fr(D), Fr(m), Fr(p))
print("mean", mean, "var", m2 - mean**2, "formula", Fr(m*p*(D-m)*(D-p), D*D*(D-1)))
