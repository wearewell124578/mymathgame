"""Exact local tests for the extension of v35, section 5, to cores with bridges.
Python 3.10+. This file has no external dependencies.
"""
from fractions import Fraction
from itertools import combinations, product
from collections import Counter


def forbidden(edges):
    """For every choice of AP midpoints test repeated points or repeated sums."""
    n = max(max(e) for e in edges) + 1
    counts = Counter()
    for mids in product(*edges):
        if len(set(mids)) != len(mids):
            continue
        mat = [[Fraction(2 if i == t else -int(i in e)) for i in range(n)]
               for e, t in zip(edges, mids)]
        piv = []
        for col in range(n):
            j = len(piv)
            v = next((v for v in range(j, len(mat)) if mat[v][col]), None)
            if v is None:
                continue
            mat[j], mat[v] = mat[v], mat[j]
            mat[j] = [x / mat[j][col] for x in mat[j]]
            for k, row in enumerate(mat):
                if k != j and row[col]:
                    mat[k] = [x - row[col]*y for x,y in zip(row,mat[j])]
            piv.append(col)
        free = [i for i in range(n) if i not in piv]
        sol = [tuple(-mat[piv.index(i)][j] if i in piv else int(i==j)
                     for j in free) for i in range(n)]
        sums = {tuple(x+y for x,y in zip(a,b)) for a,b in combinations(sol,2)}
        if len(set(sol)) < n:
            counts['duplicate'] += 1
        elif len(sums) < n*(n-1)//2:
            counts['sum'] += 1
        else:
            raise AssertionError((edges,mids))
    return counts


def parallel_groups():
    """Build unordered arms directly, not by generating a pairing first."""
    L = [frozenset(range(i, i+3)) for i in range(0,12,3)]
    U, V = frozenset((0,3,6)), frozenset((1,4,9))
    required = L + [U,V]
    pairs = [p for p in combinations(range(12),2) if not any(set(p)<=e for e in required)]
    covers = [set(c) for c in combinations(range(12),5)
              if all(e.intersection(c) for e in required)]
    def successful(s):
        used = {v//3 for v in s}
        if len(used) != 3:
            return False
        # The unused internal edge can take either endpoint.
        if 0 not in used or 1 not in used:
            return bool((U | V).intersection(s))
        # An unused outlet can serve its own vertex.
        return bool((U if 2 in used else V).intersection(s))
    bad = []
    for arms in combinations(pairs,3):
        endpoints = frozenset(x for e in arms for x in e)
        if len(endpoints) != 6 or len({x//3 for x in endpoints}) < 3:
            continue
        if any(successful(s) for s in product(*arms)):
            continue
        choices = {i for i,z in enumerate(covers) if all(z.intersection(e) for e in arms)}
        bad.append((endpoints, frozenset(arms), choices))
    assert len(bad) == 102
    total = exceptions = 0
    for (e,a,c),(f,b,d) in combinations(bad,2):
        if a&b or (e&f)-{2,5,8,11}:
            continue
        total += 1
        assert len({v//3 for v in e|f})==4
        if not c&d:
            exceptions += 1
            assert len(e|f)==12
    assert (total,exceptions)==(664,8)
    print('double pairs', len(bad), total, total-exceptions, exceptions)


def local_trees():
    """Unmarked tree on k vertices, with k-1 retained edges and k+2 deleted ends."""
    assert all(k+2>5 for k in range(4,7))
    triples = set()
    for xy,yz,zx in product(range(4),repeat=3):
        if xy+yz+zx != 4:
            continue
        deg = sorted((xy+yz,yz+zx,zx+xy))
        if deg[-1] <= 3:
            triples.add(tuple(sorted((xy,yz,zx))))
    assert triples == {(1,1,2)}
    # Three centres in the five-edge container would be too dense.
    assert 6*3 > 4*4 and 5*3+3 < 5+3+9+2
    assert 6*4 > 4*5 and 6*3+4 < 6+4+12+2
    print('three-vertex multiplicities', sorted(triples))


def barrier():
    """The general r>=13 proof is algebraic. Check the small ranges."""
    seen = set()
    for r in range(2,13):
        for half,cut in product(range(3*r+1),repeat=2):
            total = 3*r-half-cut
            if total<0 or total%2 or half>r:
                continue
            if not (r-1<=total//2<=r*(r-1)//2):
                continue
            if cut==0 and r<10:
                continue
            score = r+2*half+4*cut-11*(r%2)
            if (r,half,cut) in ((3,2,1),(5,0,1),(7,0,1)):
                seen.add((r,half,cut))
                continue
            upper = total//2 + cut
            if (r,half,cut)==(11,1,0):
                upper -= 2
            assert upper<=7*score,(r,half,cut,upper,score)
    assert seen=={(3,2,1),(5,0,1),(7,0,1)}
    assert 11*(99*3125+154*14)==3426841
    assert 7*3125+11*14==22029
    print('barrier exceptions',sorted(seen))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    for words in ('012 034 056 135 246','012 036 147 258 937 948 956'):
        print('arithmetic',words,forbidden([tuple(map(int,s)) for s in words.split()]))
    parallel_groups()
    local_trees()
    barrier()
