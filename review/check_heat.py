"""Section 11: heat eigenvalues lambda_k(D) from the gap formula and from
the orthogonal polynomials of one coordinate, and Proposition 11.2."""
from fractions import Fraction as Fr
import sympy as sp
from recurrences import row_moments, row_coeffs


def lam_gap(k, D):
    """lambda_k(D) from the gaps g_0 = 1, g_{2l-1} = g_{2l} = tanh((2l+1)v)/tanh v, D = 2cosh(2v)"""
    T = sp.symbols('T')
    tau = sp.Rational(D - 2, D + 2)          # tanh^2 v
    lam = sp.Integer(0)
    gaps = []
    for j in range(k):
        if j == 0:
            g = sp.Integer(1)
        else:
            l = (j + 1) // 2
            n = 2 * l + 1
            # tanh(n v) = ((1+T)^n - (1-T)^n)/((1+T)^n + (1-T)^n) with T = tanh v
            g = ((1 + T) ** n - (1 - T) ** n) / (((1 + T) ** n + (1 - T) ** n) * T)
            g = sp.nsimplify(sp.simplify(sp.expand(g).subs(T, sp.sqrt(tau))))
        gaps.append(g)
        lam += g
    return sp.nsimplify(lam)


def lam_poly(k, D):
    """R_k'(1)/R_k(1) for the monic orthogonal polynomial R_k of one coordinate"""
    # moments of x: m_{2j} = h(x^{2j}) = moments of Q with N=1, M=D
    mQ = row_moments(Fr(1), Fr(D), k + 1)
    mom = []
    for j in range(2 * k + 2):
        mom.append(mQ[j // 2] if j % 2 == 0 else Fr(0))
    x = sp.symbols('x')
    # Gram-Schmidt via Hankel determinants
    H = sp.Matrix(k, k, lambda i, j: sp.Rational(mom[i + j].numerator, mom[i + j].denominator))
    rhs = sp.Matrix(k, 1, lambda i, _: -sp.Rational(mom[i + k].numerator, mom[i + k].denominator))
    coef = H.LUsolve(rhs)
    R = x ** k + sum(coef[i] * x ** i for i in range(k))
    return sp.nsimplify(sp.diff(R, x).subs(x, 1) / R.subs(x, 1))


for D in [3, 4, 6]:
    for k in range(1, 9):
        a, b = lam_gap(k, D), lam_poly(k, D)
        assert sp.simplify(a - b) == 0, (D, k, a, b)
    print("D=%d: lambda_k from gaps = lambda_k from polynomials, k<=8;" % D, [lam_gap(k, D) for k in range(1, 6)])
l4, l8 = lam_gap(4, 4), lam_gap(8, 4)
print("lambda_4(4) =", l4, " lambda_8(4) =", l8)

# Proposition 11.2
E, F = row_coeffs(Fr(2), Fr(4), 4)
b = [None] + [E[m] * F[m - 1] for m in range(1, 4)]
print("b1,b2,b3 =", b[1:])
b1, b2, b3 = [sp.Rational(v.numerator, v.denominator) for v in b[1:]]
s = sp.symbols('s')
EY2 = b1 * (1 - sp.exp(-s * l4))
EY4 = (b1 + b2 + b3) * EY2 - b1 * b3 * (1 - sp.exp(-s * l8))
print("E(Y_s^4) = c s + O(s^2) with c =", sp.nsimplify(sp.diff(EY4, s).subs(s, 0)))
print("lower bound slope 36c - b1 lambda_4 =", sp.nsimplify(36 * sp.diff(EY4, s).subs(s, 0) - b1 * l4))
