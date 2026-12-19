"""Theorems 5.4, 5.5 and 6.3: Askey-Wilson identification of the
recurrences, supports, atoms, and the density picture of Section 5."""
import mpmath as mp
from recurrences import row_coeffs, rect_coeffs

mp.mp.dps = 40


def aw_coeffs(a, b, c, d, q, m):
    w = q ** m
    A = (1 - a*b*w) * (1 - a*c*w) * (1 - a*d*w) * (1 - q*w) / (a * (1 - q*w**2) * (1 - q**2 * w**2))
    if m == 0:
        C = mp.mpf(0)
    else:
        C = a * (1 - w) * (1 - b*c*w/q) * (1 - b*d*w/q) * (1 - c*d*w/q) / ((1 - w**2) * (1 - q*w**2))
    return A, C


def row_check(N, M):
    j = M - N
    t = (M - mp.sqrt(M*M - 4)) / 2
    q = t * t
    A = (N - t) / ((1 - t) * (M + 2))
    B = t * (j - t) / ((1 - t) * (M + 2))
    h = mp.sqrt(B / A)
    a, b, c, d = -h, t*h, t/h, -t*t/h
    E, F = row_coeffs(mp.mpf(N), mp.mpf(M), 12)
    err = 0
    for m in range(12):
        Aw, Cw = aw_coeffs(a, b, c, d, q, m)
        err = max(err, abs(-mp.sqrt(A*B)*Aw - F[m]), abs(-mp.sqrt(A*B)*Cw - E[m]))
    err = max(err, abs(A + B + mp.sqrt(A*B)*(a + 1/a)))
    lo = (N + 1 - 2*mp.sqrt((N*j - 1)/mp.mpf(M - 2))) / (M + 2)
    hi = (N + 1 + 2*mp.sqrt((N*j - 1)/mp.mpf(M - 2))) / (M + 2)
    err = max(err, abs(lo - (mp.sqrt(A) - mp.sqrt(B))**2), abs(hi - (mp.sqrt(A) + mp.sqrt(B))**2))
    return err, (a, b, c, d), lo, hi


for M in [3, 4, 5, 7, 10]:
    for N in range(1, M):
        err, par, lo, hi = row_check(N, M)
        assert err < mp.mpf(10)**-30, (M, N, err)
print("Theorem 5.4 coefficient identities and Theorem 5.5 endpoints: ok")


def jacobi_spectrum(alpha, beta):
    """eigenvalues and first-component weights (Gauss quadrature) of a truncated Jacobi matrix"""
    import numpy as np
    n = len(alpha)
    J = np.zeros((n, n))
    for i in range(n):
        J[i, i] = float(alpha[i])
        if i + 1 < n:
            J[i, i+1] = J[i+1, i] = float(mp.sqrt(beta[i+1]))
    ev, V = np.linalg.eigh(J)
    return list(ev), list(V[0, :]**2)


mp.mp.dps = 20
# support of Q via a long truncation: N=j=2
E, F = row_coeffs(mp.mpf(2), mp.mpf(4), 150)
alpha = [E[m] + F[m] for m in range(150)]
beta = [None] + [E[m]*F[m-1] for m in range(1, 150)]
ev, wt = jacobi_spectrum(alpha, beta)
print("N=j=2: truncated Jacobi spectrum in [%s, %s]; predicted [%s, %s]" % (
    mp.nstr(min(ev), 8), mp.nstr(max(ev), 8), mp.nstr(0.5 - 1/mp.sqrt(6), 8), mp.nstr(0.5 + 1/mp.sqrt(6), 8)))

# density at the center for N=j=2, from the Askey-Wilson weight
mp.mp.dps = 25
M, N = 4, 2
err, (a, b, c, d), lo, hi = row_check(N, M)
t = (M - mp.sqrt(M*M - 4)) / 2
q = t*t


def wtheta(th):
    z = mp.exp(1j*th)
    # |(z^2;q)_inf / ((az, bz, cz, dz; q)_inf)|^2
    P = mp.qp(z**2, q) / (mp.qp(a*z, q) * mp.qp(b*z, q) * mp.qp(c*z, q) * mp.qp(d*z, q))
    return abs(P)**2


Z = mp.quad(wtheta, [0, mp.pi])
s_of = lambda th: mp.mpf(1)/2 + mp.cos(th)/mp.sqrt(6)
dens = lambda th: wtheta(th) / Z / (mp.sin(th)/mp.sqrt(6))
print("free density at s=1/2:", mp.nstr(dens(mp.pi/2), 8), "(picture: 1.312266)")
th = mp.pi*mp.mpf(90)/100
print("free density at theta=0.9pi: s=%s dens=%s" % (mp.nstr(s_of(th), 7), mp.nstr(dens(th), 7)), "(picture: s=0.111733 dens=0.834887)")
# fourth moment from the density
m4 = mp.quad(lambda th: s_of(th)**4 * wtheta(th) / Z, [0, mp.pi])
print("fourth moment from density:", mp.nstr(m4, 15), "27/190 =", mp.nstr(mp.mpf(27)/190, 15))


# Theorem 6.3: free hypergeometric support and atom
def hyper_check(D, m, p, n=300):
    M = mp.sqrt(D)
    L, N = m / M, p / M
    E, F = rect_coeffs(L, N, M, n)
    alpha = [M*(E[k] + F[k]) for k in range(n)]
    beta = [None] + [M*M*E[k]*F[k-1] for k in range(1, n)]
    ev, wt = jacobi_spectrum(alpha, beta)
    c0 = 1 + mp.mpf((m - 2)*(p - 2)) / (D - 4)
    r = 2 / mp.mpf(D - 4) * mp.sqrt(mp.mpf((m*(D - m) - D)*(p*(D - p) - D)) / D)
    atom = max(1 - mp.mpf(m*p)/D, 0)
    near0 = sum(w for e, w in zip(ev, wt) if abs(e) < 1e-6)
    cont = [e for e in ev if abs(e) >= 1e-6]
    return c0 - r, c0 + r, min(cont), max(cont), atom, near0


mp.mp.dps = 20
for D, m, p in [(16, 2, 2), (16, 2, 4), (16, 2, 8), (10, 2, 3), (11, 3, 4), (7, 2, 3), (20, 4, 6)]:
    lo, hi, elo, ehi, atom, w0 = hyper_check(D, m, p)
    print("D=%d m=%d p=%d: predicted [%s,%s] atom %s | Jacobi: [%s,%s] mass near 0 %s" % (
        D, m, p, mp.nstr(lo, 6), mp.nstr(hi, 6), mp.nstr(atom, 6), mp.nstr(elo, 6), mp.nstr(ehi, 6), mp.nstr(w0, 6)))
