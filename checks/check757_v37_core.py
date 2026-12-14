"""Erdos #757 v37. Thirty constrained covers on a 43-point core.

python check757_v37_core.py                    # deterministic checks
python check757_v37_core.py candidate.json     # one candidate

JSON object: base is a list of 43 distinct integers. pairs is a list of
six [i,j] indices into that list, zero-based. Each pair generates one
leaf. For pair numbers 0 and 2 the first index is the midpoint of the
new edge. Use the two roots in those positions. The remaining four new
leaves are midpoints. Group leaf labels as (0,1), (2,3), (4,5).
"""
from functools import lru_cache
from itertools import combinations, product
from collections import Counter
import json
import sys
from check757_v37_ports import check_set

if not __debug__:
    raise RuntimeError("Run without -O")

TESTS = ([()] + [(i,) for i in range(6)] + list(combinations(range(6),2))
         + list(product((0,1),(2,3),(4,5))))
assert len(TESTS)==len(set(TESTS))==30


def masks(triples):
    return [sum(1<<i for i in e) for e in sorted(triples)]


@lru_cache(maxsize=200000)
def tau(edges):
    if not edges:
        return 0
    e = min(edges, key=int.bit_count)
    best = len(edges)
    while e:
        v = e & -e
        e ^= v
        best = min(best, 1+tau(tuple(f for f in edges if not v&f)))
    return best


def cost(edges):
    return tau(tuple(sorted(set(edges))))


def spectrum(n, base_edges, pairs):
    demand = masks_in_order(pairs)
    return {S:cost(base_edges+[p for i,p in enumerate(demand) if i not in S])
            for S in TESTS}


def masks_in_order(pairs):
    return [(1<<i)|(1<<j) for i,j in pairs]


def shape(B, pairs):
    n = len(B)
    assert len(pairs)==6 and all(0<=i<n and 0<=j<n and i!=j for i,j in pairs)
    E = check_set(B)
    assert len(E)==n-2
    assert {pairs[i][0] for i in (0,2)} == set(range(n))-{k for a,b,k in E}
    A = [4*x for x in B]
    leaves = [2*A[i]-A[j] if z in (0,2) else (A[i]+A[j])//2
              for z,(i,j) in enumerate(pairs)]
    EL = set(E)
    for z,(i,j) in enumerate(pairs):
        if z in (0,2):
            EL.add((j,n+z,i))
        else:
            EL.add((min(i,j),max(i,j),n+z))
    L = A+leaves
    assert check_set(L)==EL
    H = L+[2*leaves[0]-leaves[1],2*leaves[2]-leaves[3],(leaves[4]+leaves[5])//2]
    EH = EL | {(n+1,n+6,n),(n+3,n+7,n+2),(n+4,n+5,n+8)}
    assert check_set(H)==EH
    return E,EL,EH,H


def verify(B, pairs, compare=False):
    n = len(B)
    E,EL,EH,H = shape(B,pairs)
    data = spectrum(n, masks(E),pairs)
    ok = all(data[S]==(21 if len(S)<2 else 20) for S in TESTS)
    if compare or ok:
        # Independently delete the chosen leaves in the actual expanded graph.
        for S in TESTS:
            chosen = sum(1<<(n+i) for i in S)
            assert data[S]==cost([e for e in masks(EL) if not e&chosen])
    print("n,m,tau on base",n,len(E),cost(masks(E)))
    for k in range(4):
        print("omitted",k,"costs",dict(sorted(Counter(v for S,v in data.items()
                                                        if len(S)==k).items())))
    if ok:
        assert cost(masks(EH))==23
        for i,j in combinations(range(n+6,n+9),2):
            hit=(1<<i)|(1<<j)
            assert 2+cost([e for e in masks(EH) if not e&hit])>23
        print("Signal verified. The proper-subset condition is not tested.")
        print(json.dumps(H))
    else:
        print("No signal satisfying this 30-value test.")
    return ok


def self_test():
    # Exhaust all 3-graphs on four labelled vertices, with all six pairs.
    # For each graph and deletion, compare with a brute-force leaf extension.
    pairs = list(combinations(range(4),2))
    e0 = masks(list(combinations(range(4),3)))
    leaf_edges = [p|(1<<(4+i)) for i,p in enumerate(masks_in_order(pairs))]
    for sub in range(16):
        base = [e for i,e in enumerate(e0) if sub>>i&1]
        data = spectrum(4,base,pairs)
        for S in TESTS:
            remaining = base+[e for i,e in enumerate(leaf_edges) if i not in S]
            assert data[S] == min(c.bit_count() for c in range(1<<10)
                                 if all(c&e for e in remaining))
    print("16 x 30 unrestricted brute-force tests PASS")
    # A valid 43+6+3 geometry, constructed independently of its cover values.
    from finite757_v15 import copies, O
    B = sorted(set().union(*copies([O]*4)))
    for i in (2,6,8,10,15):
        B = sorted([2*x for x in B]+[B[0]+B[i]])
    pairs = [(0,26),(18,37),(42,11),(14,41),(5,23),(14,35)]
    assert len(B)==43 and not verify(B,pairs,compare=True)
    print("v37 core geometry and value checks PASS")


if __name__=="__main__":
    if len(sys.argv)==1:
        self_test()
    else:
        with open(sys.argv[1],encoding="utf-8-sig") as stream:
            data=json.load(stream)
        B = data["base"]
        pairs = data["pairs"]
        if len(B)!=43 or not all(type(v) is int for v in B):
            raise ValueError("base needs 43 integers")
        if len(pairs)!=6 or any(len(p)!=2 or not all(type(i) is int for i in p) for p in pairs):
            raise ValueError("pairs needs six index pairs")
        try:
            verify(B,pairs)
        except AssertionError as exc:
            raise ValueError("Check integer realization, pair ordering, and all unintended relations") from exc
