"""Weingarten calculus for the free orthogonal group O_M^+ and the free
permutation group S_D^+, with exact rational or high precision arithmetic.

Conventions: positions are 0,...,n-1; a pairing is a tuple partner[i];
a partition is a tuple of block labels.  Haar integrals follow
Banica-Collins:  h(u_{i1 j1}...u_{in jn}) = sum_{pi,sigma} delta_pi(I) W(pi,sigma) delta_sigma(J),
with W = G^{-1}, G(pi,sigma) = M^{|pi v sigma|}.
"""
from fractions import Fraction
from functools import lru_cache
import itertools


@lru_cache(maxsize=None)
def nc_pairings(n):
    """Noncrossing pairings of n points, as partner tuples."""
    if n == 0:
        return [()]
    if n % 2:
        return []
    out = []
    # point 0 is paired with an odd position 2a+1
    for j in range(1, n, 2):
        for inner in nc_pairings(j - 1):
            for outer in nc_pairings(n - j - 1):
                p = [None] * n
                p[0] = j
                p[j] = 0
                for a, b in enumerate(inner):
                    p[1 + a] = 1 + b
                for a, b in enumerate(outer):
                    p[j + 1 + a] = j + 1 + b
                out.append(tuple(p))
    return out


@lru_cache(maxsize=None)
def nc_partitions(k):
    """Noncrossing partitions of k points, as tuples of block labels."""
    res = []
    for labels in _set_partitions(k):
        if _is_noncrossing(labels):
            res.append(labels)
    return res


def _set_partitions(k):
    def rec(i, labels, nb):
        if i == k:
            yield tuple(labels)
            return
        for b in range(nb + 1):
            labels.append(b)
            yield from rec(i + 1, labels, max(nb, b + 1))
            labels.pop()
    yield from rec(0, [], 0)


def _is_noncrossing(labels):
    k = len(labels)
    for a, b, c, d in itertools.combinations(range(k), 4):
        if labels[a] == labels[c] and labels[b] == labels[d] and labels[a] != labels[b]:
            return False
    return True


class UF:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            self.p[a] = b


def blocks_of_join(n, pairs_lists):
    """Number of blocks of the join of several partitions of n points,
    each given as a list of pairs (i,j) to be identified."""
    uf = UF(n)
    for pl in pairs_lists:
        for i, j in pl:
            uf.union(i, j)
    return len({uf.find(i) for i in range(n)})


def pairing_pairs(p):
    return [(i, p[i]) for i in range(len(p)) if i < p[i]]


def partition_pairs(labels):
    first = {}
    out = []
    for i, b in enumerate(labels):
        if b in first:
            out.append((first[b], i))
        else:
            first[b] = i
    return out


def solve(G, rhs, zero=Fraction(0)):
    """Solve G x = rhs by Gaussian elimination (exact for Fractions)."""
    n = len(G)
    A = [list(G[i]) + [rhs[i]] for i in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != zero)
        A[c], A[piv] = A[piv], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != zero:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] for i in range(n)]


def inverse(G, one=Fraction(1), zero=Fraction(0)):
    n = len(G)
    cols = []
    for j in range(n):
        e = [one if i == j else zero for i in range(n)]
        cols.append(solve(G, e, zero))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


@lru_cache(maxsize=None)
def gram_O(n, M):
    P = nc_pairings(n)
    return [[M ** blocks_of_join(n, [pairing_pairs(a), pairing_pairs(b)]) for b in P] for a in P]


@lru_cache(maxsize=None)
def row_coefficients(n, M):
    """c_sigma = sum_pi W(pi,sigma): first-row integration coefficients."""
    G = gram_O(n, M)
    one = M ** 0
    return solve(G, [one] * len(G), one - one)


def row_integral(n, M, constraint_pairs, ranges):
    """h_M of sum over index tuples of x_{j_1}...x_{j_n}, where the index
    variables are the positions, positions in constraint_pairs are forced
    equal, and position i ranges over the finite set ranges[i]."""
    P = nc_pairings(n)
    c = row_coefficients(n, M)
    tot = 0
    for coef, s in zip(c, P):
        uf = UF(n)
        for i, j in constraint_pairs + pairing_pairs(s):
            uf.union(i, j)
        blocks = {}
        for i in range(n):
            r = uf.find(i)
            blocks[r] = ranges[i] if r not in blocks else (blocks[r] & ranges[i])
        cnt = 1
        for v in blocks.values():
            cnt *= len(v)
        tot += coef * cnt
    return tot


def full_integral(n, M, row_pairs, row_ranges, col_pairs, col_ranges):
    """h of sum over row and column index tuples of u_{i1 j1}...u_{in jn}."""
    P = nc_pairings(n)
    G = gram_O(n, M)

    def counts(pairs, ranges):
        out = []
        for s in P:
            uf = UF(n)
            for i, j in pairs + pairing_pairs(s):
                uf.union(i, j)
            blocks = {}
            for i in range(n):
                r = uf.find(i)
                blocks[r] = ranges[i] if r not in blocks else (blocks[r] & ranges[i])
            cnt = 1
            for v in blocks.values():
                cnt *= len(v)
            out.append(cnt)
        return out
    a = counts(row_pairs, row_ranges)
    b = counts(col_pairs, col_ranges)
    x = solve(G, [M ** 0 * v for v in b], M ** 0 - M ** 0)   # x = W b, W symmetric
    return sum(a[i] * x[i] for i in range(len(P)))


@lru_cache(maxsize=None)
def gram_S(k, D):
    NC = nc_partitions(k)
    return [[D ** blocks_of_join(k, [partition_pairs(a), partition_pairs(b)]) for b in NC] for a in NC]


def magic_moment(k, D, m, p):
    """h(H^k) for H the upper left m x p rectangle sum of the magic unitary of S_D^+ (D >= 4)."""
    NC = nc_partitions(k)
    G = gram_S(k, D)
    one = D ** 0
    nb = [len(set(a)) for a in NC]
    x = solve(G, [one * p ** b for b in nb], one - one)
    return sum(m ** nb[i] * x[i] for i in range(len(NC)))
