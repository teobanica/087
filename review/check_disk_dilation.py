"""Theorem 12.4: on random matrix points (x,y) of the free disk, the two
completely positive pieces are built from self-adjoint contractions and
add up to (c x, c y) with c = sqrt(27/40), with units adding to one."""
import numpy as np
rng = np.random.default_rng(1)


def fun(X, f):
    w, V = np.linalg.eigh(X)
    return (V * f(w)) @ V.T


a, b, c = 2/np.sqrt(5), 1/np.sqrt(5), np.sqrt(27/40)
L = lambda t: 1/8 + 3*t**2/4
H = lambda t: 1/2 - 3*t**2/8
f = lambda t: c*t/(a*L(t) + b*H(t))
worst = 0
for trial in range(200):
    n = rng.integers(2, 7)
    X = rng.normal(size=(n, n)); X = X + X.T
    Y = rng.normal(size=(n, n)); Y = Y + Y.T
    sc = np.sqrt(np.linalg.eigvalsh(X @ X + Y @ Y).max()) * rng.uniform(1, 1.3)
    X, Y = X/sc, Y/sc
    def piece(X, Y):
        P = 0.5*np.eye(n) + 3/8*(X @ X - Y @ Y)
        Pm = fun(P, lambda w: w**-0.5); Pp = fun(P, np.sqrt)
        T = Pm @ fun(X, lambda w: L(w)*f(w)) @ Pm
        U = Pm @ fun(Y, lambda w: H(w)*f(w)) @ Pm
        nT, nU = np.abs(np.linalg.eigvalsh(T)).max(), np.abs(np.linalg.eigvalsh(U)).max()
        return P, Pp @ (a*T) @ Pp, Pp @ (b*U) @ Pp, max(nT, nU)
    P1, x1, y1, n1 = piece(X, Y)
    P2, y2, x2, n2 = piece(Y, X)
    worst = max(worst, n1 - 1, n2 - 1)
    assert np.allclose(P1 + P2, np.eye(n))
    assert np.allclose(x1 + x2, c*X) and np.allclose(y1 + y2, c*Y)
print("200 random disk points: pieces add up correctly; max(norm of T,U) - 1 =", worst)
print("c =", c, " upper bound of Thm 12.3 at N=2:", (1 + 1/64)**-0.5)
