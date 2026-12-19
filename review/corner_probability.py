"""Section 9, M=4: probability of the corner Q_1 > 1/2, Q_2 < 1/4 for the
Askey-Wilson chain, computed from the Askey-Wilson densities."""
import mpmath as mp
mp.mp.dps = 12
M = mp.mpf(4)
t = (M - mp.sqrt(M*M - 4)) / 2
q = t*t


def weight(th, a, b, c, d):
    z = mp.exp(1j*th)
    P = mp.qp(z**2, q) / (mp.qp(a*z, q) * mp.qp(b*z, q) * mp.qp(c*z, q) * mp.qp(d*z, q))
    return abs(P)**2


def law_mass(a, b, c, d, lo_th, hi_th):
    """probability of theta in [lo_th, hi_th] for the AW law (y = cos theta)"""
    f = lambda th: weight(th, a, b, c, d)
    return mp.quad(f, [lo_th, hi_th]) / mp.quad(f, [0, mp.pi/2, mp.pi])


# law of Y_1: N=1, h=1: parameters (-1, t, t, -t^2); Q_1 = 1/3 + Y_1/3
r, s = mp.mpf(1), 1/t
# Q_2 = 1/2 + Y_2/sqrt(6) < 1/4  <=>  Y_2 < -sqrt(6)/4  <=>  theta > acos(-sqrt(6)/4)
th2 = mp.acos(-mp.sqrt(6)/4)


def inner(th1):
    c = mp.sqrt(r/s) * mp.exp(1j*th1)
    return law_mass(t*mp.sqrt(s), -q*mp.sqrt(s), c, mp.conj(c), th2, mp.pi)


f1 = lambda th: weight(th, -1, t, t, -t*t)
Z1 = mp.quad(f1, [0, mp.pi/2, mp.pi])
# Q_1 > 1/2 <=> Y_1 > 1/2 <=> theta_1 < pi/3
P = mp.quad(lambda th: f1(th) * inner(th), [0, mp.pi/3]) / Z1
print("P(Q1 > 1/2) =", mp.nstr(mp.quad(f1, [0, mp.pi/3]) / Z1, 6))
print("P(Q1 > 1/2, Q2 < 1/4) =", mp.nstr(P, 6))
