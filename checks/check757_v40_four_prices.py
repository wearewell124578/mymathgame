"""Erdos #757, draft 40. Four-mark price tests. Python 3.10+, standard library.

Checks the possible patterns of marked incidences, integer budgets and
the residue classes. No search over all hypergraphs is claimed.
"""
from collections import Counter
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

P = frozenset(range(4))
pairs = tuple(frozenset(e) for e in combinations(P, 2))
options = pairs + tuple(frozenset(e) for e in combinations(P, 3))


def marked_patterns():
    """Use each common pair at most once, and marks have degree 1 or 2.

    Only local necessary conditions are tested. If two degree-2 marks
    are nonadjacent, their complement must have a private common edge
    after the two deletions. At least one survivor has become a leaf.
    """
    counts = Counter()
    for k in range(5):
        for edges in combinations(options, k):
            if any(len(a & b) > 1 for a, b in combinations(edges, 2)):
                continue
            inc = [sum(v in e for e in edges) for v in P]
            if max(inc) > 2:
                continue
            for leaves_count in range(5):
                for leaves in combinations(P, leaves_count):
                    if any(inc[v] for v in leaves):
                        continue
                    twos = P.difference(leaves)
                    deg = [1 + (v in twos) for v in P]
                    private = [deg[v] - inc[v] for v in P]
                    for pair in pairs:
                        if not pair <= twos or any(pair <= e for e in edges):
                            continue
                        complement = P - pair
                        if complement not in edges or not any(
                                private[v] == 0 for v in complement):
                            break
                    else:
                        kind = (leaves_count, tuple(sorted(map(len,edges))),
                                tuple(sorted(private)))
                        counts[kind] += 1
    assert counts == Counter({
        (0, (2, 2, 2), (0, 0, 0, 2)): 4,
        (1, (2, 2, 2), (0, 0, 0, 1)): 4,
        (1, (3,), (1, 1, 1, 1)): 4,
        (2, (2,), (1, 1, 1, 1)): 6,
        (3, (), (1, 1, 1, 2)): 4,
        (4, (), (1, 1, 1, 1)): 1,
    })
    print("marked incidence signatures", sorted(counts.items()))


def budgets():
    # 35 per vertex, 24 per edge, 129 per paid transversal point.
    for g in range(50):
        assert g+22 < 83 and g+46-35 < 70
        assert g+59-4*24 <= 12
        assert g+59-3*24 <= 36
        assert g+59-3*24+35 < 83
        assert g+22-35 < 38
        r=g+59-2*24
        assert r <= 60 and r-2-35 < 35 and r-2-46 <= 12
        t=g+118-5*24
        assert t <= 47 and t-35 <= 12 and t+22 < 70
        v=t+46
        assert v <= 93 < 94
        assert v-83 <= 10 and v-35 < 70 and v-59 < 35
        assert v-105 < 0 and v+22-3*35 <= 10
    assert 47+35 < 83 and 47-2-35 <= 12 and 47-46 <= 1
    assert 25+46 < 83 and 25+35 < 83
    assert 71+59-2*24 < 83
    print("local integer budgets verified")


def application():
    for n in range(1,47):
        h=2 if n==3 else (70*n+50+128)//129
        assert 9*h >= 5*n
    for D, bound, cap in ((2,50,49),(3,39,45),(4,46,71),
                          (5,53,97),(6,51,108),(7,40,104)):
        sizes=[n for n in range(1,bound) if (4*n-D)%9==0]
        assert max(sizes)==bound-9
        for n in sizes:
            tau=(4*n-D)//9
            assert (4*bound-D)%9==0
            for d in range(2, n+1):
                g=59*n-24*d-129*tau
                assert 3*g==5*n+43*D-72*d
                assert g<=cap-24*(d-2)
        print(f"D={D}: excluded sizes {sizes}, next = {bound}")
    assert all(5*n-72*2 < 0 for n in range(1,28))


def low_price_cases():
    def g(n,d,tau):
        return 59*n-24*d-129*tau
    # Weights with three unusable vertices and no joint cover of cost tau+1.
    assert 71+11 < 83 and 71-70 <= 1
    assert g(45,3,20)==3 and g(42,3,18)==84
    for D,n,expected in ((4,46,86),(5,44,97)):
        t=(4*n-D)//9
        assert g(n,2,t)==expected and g(n,3,t)<83
        assert g(n-2,3,t-1)==expected-13
        if D==5:
            assert g(n-2,3,t-1)==84
        for j in range(4):
            assert g(n-3,2+j,t-1)==expected-48-24*j
    assert 49+22<=71 and 49+46==95 and 38+46==84
    assert g(40,3,17)==95 and g(41,3,18)==25
    assert 41%3 and 38%3
    # Weights with four unusable vertices and every triple excluded.
    remaining=[]
    for D,max_n in ((6,42),(7,31)):
        for n in range(4,max_n+1):
            if (4*n-D)%9: continue
            t=(4*n-D)//9
            for d in range(2,n):
                z=g(n,d,t)
                if z<85: continue
                assert d==2 and z<=108
                if z>=107: assert n==42 and z-107<=1
                assert (z-83 <= 21) or (n==42 and z-83==25)
                remaining.append((n,z))
    assert remaining==[(33,93),(42,108),(22,89),(31,104)]
    assert 21+46 < 70 and 25+46-70 <= 1 and 108-2==106
    # Forced degrees and disjoint pairs at the remaining D=4 boundary.
    assert g(44,2,19)==97 and g(42,4,18)==60
    assert g(43,2,19)==38 and g(42,3,18)==84
    for i,(tau,z) in enumerate(((15,115),(16,69),(17,23),(17,106),(18,60),(19,14),(19,97))):
        n,m=38+i,30+2*i
        assert g(n,n-m,tau)==z
    assert 23-24<0 and g(38,8,16)<0
    for pair in combinations('abc',2):
        assert set(pair)&set('ab') and set(pair)&set('bc')
    print("three and four unusable vertices; possible (n,g) before last test", remaining)


if __name__ == "__main__":
    marked_patterns()
    budgets()
    application()
    low_price_cases()
