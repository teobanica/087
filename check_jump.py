"""Theorem 11.3. Symbolic mass and numerical jump rate on the disk.

Run with Python 3, SymPy and mpmath. The reported disk rate concerns a
start at a=1/2 and the set |Q_s-1/2|>1/6. Numerical checks use successively
larger truncations of the jump kernel, Askey-Wilson product and quadrature.
"""
import mpmath as mp
import sympy as sp


def check_mass():
    M, N, a = sp.symbols("M N a")
    j = M - N
    u = (M - 2) / (M + 2)  # tanh(v)^2
    g1 = (3 + u) / (1 + 3*u)
    g3 = (5 + 10*u + u**2) / (1 + 10*u + 5*u**2)
    L1, L2 = sp.factor(1 + g1), sp.factor(1 + 2*g1 + g3)
    z = a - N/M
    D = (M - 2*N)*(M - 2) / (M*(M**2 - 2))
    V = N*j / (M**2*(M + 1))
    # Differentiate T_s((Q-a)^2)(a) in the basis 1, z, z^2-D*z-V.
    slope = (2*L1 - L2)*z**2 + (L2 - L1)*D*z + L2*V
    mass = 2*(M*(M-1)*a*(1-a) + N*(j-1)*(1-a) + j*(N-1)*a)
    mass /= (M-1)*(M**2-M-1)
    assert sp.cancel(slope - mass) == 0
    print("Symbolic mass identity verified, lambda_4(M) =", L2)


def disk(n):
    # J here denotes multiplication by y = Q - 1/2.
    t = 2 - mp.sqrt(3)
    q = t*t
    v = -mp.log(t)/2
    r = [mp.mpf(0)]
    for _ in range(n + 1):
        r.append(1/(4-r[-1]))
    d = [0] + [mp.sqrt(r[m]/(4*(1+r[m])*(1+r[m-1]))) for m in range(1, n+2)]

    def p(y):
        vals = [1, y/d[1]]
        for m in range(1, n):
            vals.append((y*vals[m] - d[m]*vals[m-1])/d[m+1])
        return vals

    # L[m+1] - L[m], where L[m] = lambda_(2m)(4).
    g = [mp.tanh((2*m+1)*v)/mp.tanh(v) for m in range(n+2)]
    gap = [g[m]+g[m+1] for m in range(n+1)]
    # Only diagonals 0 and +/-2 survive in 2 J L J - J^2 L - L J^2.
    # Include the path n -> n+1 -> n before cutting the series at n.
    u = p(0)
    edge = [0] + [d[m+1]**2*gap[m] for m in range(n+1)]
    coeff = [2*(edge[m+1] - edge[m])*u[m] for m in range(n+1)]
    for m in range(n-1):
        c = d[m+1]*d[m+2]*(gap[m]-gap[m+1])
        coeff[m] += c*u[m+2]
        coeff[m+2] += c*u[m]

    def weight(theta):
        # Paired disk parameters +/-sqrt(t), +/-t^(3/2).
        # The denominator of the AW product is (t exp(2i theta);q)_inf.
        z = mp.exp(2j*theta)
        w = 1
        for _ in range(n):
            w *= (1-z)/(1-t*z)
            z *= q
        return abs(w)**2

    nodes, weights = mp.gauss_quadrature(3*n, "legendre")
    scale = mp.sqrt(6)
    def integrate(limit, func):
        return limit/2 * mp.fsum(
            w*weight(th)*func(mp.cos(th)/scale)
            for x, w in zip(nodes, weights) for th in [limit*(1+x)/2])

    def R(y):
        return mp.fdot(coeff, p(y))

    # Symmetry lets us integrate over one half of the support.
    Z = integrate(mp.pi/2, lambda y: 1)
    mass = integrate(mp.pi/2, R)/Z
    fourth = integrate(mp.pi/2, lambda y: y*y*R(y))/Z
    rate = integrate(mp.acos(1/scale), lambda y: R(y)/y**2)/Z
    err = max(abs(mass-mp.mpf(10)/33), abs(fourth-mp.mpf(310)/23001))
    print("degree %d, moment error %s, jump rate %s" %
          (n, mp.nstr(err, 4), mp.nstr(rate, 25)))
    assert err < mp.mpf(10)**(-n+2)
    return rate


if __name__ == "__main__":
    check_mass()
    mp.mp.dps = 60
    rates = [disk(n) for n in (12, 24, 36)]
    assert abs(rates[-1] - rates[-2]) < mp.mpf("1e-22")
    assert mp.mpf(4190)/23001 < rates[-1] < mp.mpf(360)/33
