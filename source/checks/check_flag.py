"""Small exact tests for the single hyperplane chain in Lemma 4.1."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError('Run without -O')


def check(d):
    # Index zero is kept in the functions but excluded from the score.
    points = tuple(product(range(3), repeat=d))
    n = len(points)
    weights = [[0] * n, [19] + [0]*(n-1), [1]*n,
               [int(i == n-1) for i in range(n)],
               [(7*i**3 + 2*i + 3) % 23 for i in range(n)]]
    totals = [sum(w[1:]) for w in weights]
    m = sum(t > 0 for t in totals)
    A = [Q(0)] + [sum(Q(w[i], t) for w,t in zip(weights, totals) if t)
                  for i in range(1, n)]
    assert sum(A) == m
    U = tuple(range(n))
    def score(H):
        return sum((A[i] for i in H), Q(0))
    for r in range(d, 0, -1):
        kernels = {tuple(i for i in U if sum(a*b for a,b in zip(u, points[i])) % 3 == 0)
                   for u in points[1:]}
        kernels.discard(U)
        assert len(kernels) == (3**r-1)//2
        ratio = Q(3**(r-1)-1, 3**r-1)
        assert sum(map(score, kernels)) == score(U)*ratio*len(kernels)
        U = min(kernels, key=lambda H: (score(H), H))
        assert len(U) == 3**(r-1) and U[0] == 0
        for w,t in zip(weights, totals):
            assert sum(w[i] for i in U[1:]) <= m*t*Q(len(U)-1, n-1)
    assert U == (0,)
    print(f"F_3^{d}, {len(weights)} functions, {m} positive off zero, all {d} cuts PASS")


for dimension in range(1, 6):
    check(dimension)
