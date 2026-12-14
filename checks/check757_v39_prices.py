"""Deterministic checks for the v39 endpoint-slope supplement."""
from itertools import combinations, combinations_with_replacement
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Run without -O")


def small_graphs():
    total, legal, evaluated = 0, 0, 0
    for n in range(1, 7):
        verts = tuple(range(n))
        pairs = list(combinations(verts, 2))
        coords = [2*5**i for i in verts]
        for mask in range(1 << len(pairs)):
            total += 1
            edges = [e for j, e in enumerate(pairs) if mask >> j & 1]
            ngh = [set() for i in verts]
            for i, j in edges:
                ngh[i].add(j)
                ngh[j].add(i)
            if any(len(ngh[i] & ngh[j]) >= 1 + int(j not in ngh[i])
                   for i, j in pairs):
                continue
            legal += 1
            points = coords + [5**i + 5**j for i, j in edges]
            assert len(set(points)) == len(points)
            sums = {}
            for i, j in combinations_with_replacement(range(len(points)), 2):
                sums.setdefault(points[i] + points[j], []).append((i, j))
            actual = {frozenset(u) for u in sums.values() if len(u) > 1}
            expected = {frozenset((edge, (n+j, n+j))) for j, edge in enumerate(edges)}
            assert actual == expected
            for four in combinations(points, 4):
                assert len({abs(i-j) for i, j in combinations(four, 2)}) >= 5
            if n > 5:
                continue
            covers = [(x.bit_count(), y.bit_count()) for x in range(1 << n)
                      for y in range(1 << len(edges))
                      if all((x >> i | x >> j | y >> k) & 1
                             for k, (i, j) in enumerate(edges))]
            omissions = [(n-u.bit_count(), sum((u >> i & u >> j) & 1
                                               for i, j in edges)) for u in range(1 << n)]
            for s, t in [(0, 1), (1, 0), (1, 1), (3, 2), (4, 1), (1, 7)]:
                assert min(s*i+t*j for i, j in covers) == min(s*i+t*j for i, j in omissions)
                evaluated += 1
    print("graphs, girth >=5, price checks:", total, legal, evaluated)


def check_root_pairing():
    assert (1-Q(292893,10**6))**2 > Q(1,2) > (1-Q(292894,10**6))**2
    for p in [Q(j,1000) for j in range(293)]+[Q(292893,10**6)]:
        b=(1-p)**2
        assert b >= Q(1,2)
        assert 0 <= (2*b-1)/b <= 1
        assert 1-b+b*((2*b-1)/b)==b
        events=[p*(1-p),p*(1-p),p**2]
        assert sum(events)==1-b<=b
        for odd in range(8):
            hit=sum(weight for j,weight in enumerate(events) if (odd>>j)&1)
            paired=sum(weight for j,weight in enumerate(events) if not ((odd>>j)&1))
            assert hit+paired+(2*b-1)==b
    print("tree-layer and root-pair probabilities verified")


def check_numbers():
    D = 10**8
    N = 10**40
    eps = Q(1, 1000)
    assert eps**2*D >= 100
    assert N >= max(4/eps, 32*D**3/eps)
    assert 8*D**3/(eps*N) <= Q(1, 4)
    s = Q(1, 2)
    z = Q(8, 9)
    t = Q(9, 16*D)
    F = lambda x: 3*min(x, 1-x)
    assert D == s/(z*t)
    assert z == 1-(4*s-F(s))/(9*s)
    beta = (4*t+F(1-t))/(9*t)
    assert beta == Q(7, 9)
    assert z**2-eps-(1+eps)*beta == Q(1, 81)-16*eps/9 > 0
    assert (5+2*Q(3, 2))**2/9-4 == Q(28, 9)
    poly = lambda x: 2*x**3+8*x**2-52*x+33
    assert poly(Q(2938, 1000)) < 0 < poly(Q(2939, 1000))
    for j in range(1, 401):
        a = Q(j, 100)
        assert (2*a-3)*((5+a)**2-36)-9*a*a == poly(a)
    assert (31+2*Q(8845,100000))**2 < 18**2*3 < (31+2*Q(8846,100000))**2
    print("exact constants and polynomial checks passed")



def check_three_parts():
    # Measure prices in units of 1/D, and multiply the two budgets by 9D.
    D = 100
    L = [max(x, 4*x-3*D//2, 9*x-5*D) for x in range(D+1)]
    M = [4*D-L[D-x] for x in range(D+1)]
    for x in range(D+1):
        assert M[x] >= L[x] >= 9*x-5*D
        assert M[x]+2*L[x] >= 9*x
        assert M[x] == min(9*x, 4*x+3*D//2, x+3*D)
        if x <= 3*D//10:
            assert M[x] == 9*x
        for z in range(D+1-x):
            assert M[x+z] >= M[x]+L[z]
            assert L[x+z] >= L[x]+L[z]
            d = min(z, max(0, D//2-x))
            A = M[x+z]+L[x+z]+L[x]-9*x
            B = M[x+z]+2*L[x]+L[z]-9*x
            assert A >= 5*z+3*d
            assert B >= 2*z+6*d
            for y in range(D+1-z-x):
                d2 = min(z, max(0, D//2-y))
                assert d+d2 >= z
    print("three-piece cost and dual bounds checked at denominator 100")


def check_actual_loose_cycles():
    from itertools import product
    from random import Random
    rng = Random(75739)
    D = 10
    L = [max(x, 4*x-3*D//2, 9*x-5*D) for x in range(D+1)]
    M = [4*D-L[D-x] for x in range(D+1)]
    count = 0
    for k in range(3, 10):
        edges = [((i-1) % k, i, i+k) for i in range(k)]
        covers = []
        for x in product(range(2), repeat=k):
            chosen = [i for i in range(k) if x[i]]
            chosen += [k+i for i in range(k) if not (x[i-1] or x[i])]
            covers.append(chosen)
        # For any price vector, find the cheapest valid assignment of distinct
        # middle labels. Compare against unrestricted hitting sets.
        centres = {tuple(sorted(cs)) for cs in product(*edges) if len(set(cs)) == k}
        centres = [list(cs) for cs in centres]
        prices = (product([3, 5, 7, 10], repeat=2*k) if k == 3
                  else ([rng.randrange(1, 11) for i in range(2*k)] for _ in range(120)))
        for w in prices:
            tau = min(sum(w[i] for i in C) for C in covers)
            base = sum(L[j] for j in w)
            add = [M[j]-L[j] for j in w]
            budget = base + min(sum(add[i] for i in C) for C in centres)
            assert budget >= 9*tau
            count += 1
    print("loose-cycle cost comparisons for all orientations:", count)

if __name__ == "__main__":
    check_numbers()
    check_root_pairing()
    small_graphs()
    check_three_parts()
    check_actual_loose_cycles()
