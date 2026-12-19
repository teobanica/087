"""Intermediate closed forms in the proofs of Theorems 5.4 and 6.3:
F_m, E_m as products in w = q^m, and the atom weight of Theorem 6.3."""
import mpmath as mp
from recurrences import row_coeffs, rect_coeffs
mp.mp.dps = 40
worst = 0
for M in [3, 4, 5.5, 9]:
    M = mp.mpf(M); t = (M - mp.sqrt(M*M-4))/2; q = t*t
    for N in [1, 2, 2.5]:
        N = mp.mpf(N)
        if N >= M - 1 + 1e-9: continue
        j = M - N
        A = (N - t)/((1 - t)*(M + 2)); B = t*(j - t)/((1 - t)*(M + 2)); h2 = B/A
        assert abs(h2 - (1 - N*t)/(N - t)) < 1e-30
        E, F = row_coeffs(N, M, 10)
        for m in range(10):
            w = q**m
            Fc = A*(1 + t*h2*w)*(1 - q*w)/((1 - t*w)*(1 + q*w))
            Ec = B*(1 - w)*(1 + t*w/h2)/((1 - t*w)*(1 + w))
            worst = max(worst, abs(Fc - F[m]), abs(Ec - E[m]))
print("Theorem 5.4 closed forms, worst error:", mp.nstr(worst, 3))

worst = 0
for (D, m, p) in [(7, 2, 3), (10, 2, 5), (16, 3, 4), (30, 5, 12)]:
    M = mp.sqrt(D); L, N = m/M, p/M
    t = (M - mp.sqrt(M*M-4))/2; q = t*t
    g2 = (1 - L*t)/(L - t); h2 = (1 - N*t)/(N - t)
    A = t*(L - t)*(N - t)/(1 - t*t)**2; B = A*g2*h2
    E, F = rect_coeffs(L, N, M, 10)
    for k in range(10):
        w = q**k
        Fc = A*(1 + t*g2*w)*(1 + t*h2*w)*(1 - q*w)**2/((1 - q*w*w)*(1 - q*q*w*w))
        Ec = 0 if k == 0 else B*(1 - w)**2*(1 + t*w/g2)*(1 + t*w/h2)/((1 - w*w)*(1 - q*w*w))
        worst = max(worst, abs(Fc - F[k]), abs(Ec - E[k]))
    # atom weight
    a = -mp.sqrt(g2*h2); b = t*mp.sqrt(g2/h2); c = t*mp.sqrt(h2/g2); d = -q/mp.sqrt(g2*h2)
    if abs(a) > 1:
        qp = lambda x: mp.qp(x, q)
        wgt = qp(a**-2)*qp(b*c)*qp(b*d)*qp(c*d)/(qp(b/a)*qp(c/a)*qp(d/a)*qp(a*b*c*d))
        worst = max(worst, abs(wgt - (1 - L*N)), abs(L - (1 + t*g2)/(g2 + t)))
        print("D,m,p =", (D, m, p), "atom weight", mp.nstr(wgt, 12), " 1-mp/D =", mp.nstr(1 - mp.mpf(m*p)/D, 12))
print("Theorem 6.3 closed forms and atom, worst error:", mp.nstr(worst, 3))
