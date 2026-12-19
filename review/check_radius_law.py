"""Proposition 5.3 and Section 2-3 numbers: moments of Q = x_1^2+...+x_N^2
for the first row of O_M^+, Weingarten versus recurrence."""
from fractions import Fraction as Fr
from freeortho import row_integral
from recurrences import row_moments


def Q_moment(k, N, M):
    n = 2 * k
    pairs = [(2 * a, 2 * a + 1) for a in range(k)]
    ranges = [frozenset(range(N))] * n
    return row_integral(n, Fr(M), pairs, ranges)


ok = True
for M in [2, 3, 4, 5, 6]:
    for N in range(1, M):
        kmax = 5 if M <= 4 else 4
        rec = row_moments(Fr(N), Fr(M), kmax)
        for k in range(kmax + 1):
            w = Q_moment(k, N, M)
            if w != rec[k]:
                ok = False
                print("MISMATCH", M, N, k, w, rec[k])
        print("M=%d N=%d moments up to %d agree" % (M, N, kmax), rec[:4])
print("all agree:", ok)

# Section 2-3 numbers for the projected disk N=j=2
M, N = 4, 2
print("tau(Q),tau(Q^2),tau(Q^3) =", [Q_moment(k, N, M) for k in (1, 2, 3)])
# sum_i tau(Q x_i Q x_i): word x_j x_j x_i x_k x_k x_i
R = [frozenset(range(N))] * 6
QPhiQ = row_integral(6, Fr(M), [(0, 1), (2, 5), (3, 4)], R)
print("sum_i tau(Q x_i Q x_i) =", QPhiQ, " commutator sum =", 2 * Q_moment(3, N, M) - 2 * QPhiQ)
# single coordinate commutator tau([Q,x_1]^*[Q,x_1])
one = frozenset([0])
R1 = [frozenset(range(N))] * 6
R1[2] = one; R1[5] = one
x1QQx1 = row_integral(6, Fr(M), [(0, 1), (3, 4)], R1)   # Q x1 Q x1 with i=1 fixed
# tau(Q^2 x1^2): word x_j x_j x_k x_k x_1 x_1
R2 = [frozenset(range(N))] * 6
R2[4] = one; R2[5] = one
Q2x1 = row_integral(6, Fr(M), [(0, 1), (2, 3)], R2)
print("tau([Q,x_1]^*[Q,x_1]) =", 2 * Q2x1 - 2 * x1QQx1)
# fourth moment of the free Q for the disk
print("tau(Q^4) =", Q_moment(4, 2, 4))
# moments of the radial and projected volumes, Section 2
for N in [2, 3]:
    M = N + 2
    x14 = row_integral(4, Fr(M), [], [frozenset([0])] * 4)
    print("N=%d  tau_{N,2}(x1^4) =" % N, x14, " formula", Fr(2, (N + 2) * (N + 3)))
# variance formula N j/(M^2(M+1))
for M in [3, 5, 7]:
    for N in range(1, M):
        v = Q_moment(2, N, M) - Q_moment(1, N, M) ** 2
        assert v == Fr(N * (M - N), M * M * (M + 1))
print("variance formula ok")
