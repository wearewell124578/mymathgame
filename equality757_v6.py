"""Finite step in the equality classification. Python 3.10+, no -O.
Both tests check every pair matching, using independent enumeration orders.
"""
from itertools import combinations
from collections import Counter
from functools import cache

U = [(0,1,4),(0,2,5),(1,2,3),(0,6,7),(6,8,9),(7,8,4),(7,9,5)]
V = [f for f in U if 1 not in f]
def shifted(E):
    return [tuple(x+10 for x in f) for f in E]
M = V + shifted(V) + [(20,2,12),(20,0,4),(20,10,14)]
def glue(x,y):
    return U + [(10,x,14),(10,y,15)] + shifted(U[3:])

def matching(t):
    if not t:
        yield ()
        return
    for j in range(1,len(t)):
        for m in matching(t[1:j]+t[j+1:]):
            yield ((t[0],t[j]),)+m

def check(E):
    deg = Counter(sum(E,()))
    vertices = sorted(deg)
    assert len(vertices)==17 and len(E)==13 and Counter(deg.values())=={2:12,3:5}
    assert all(len(set(e)&set(f))<=1 for e,f in combinations(E,2))
    def hit(t):
        return all(not t.isdisjoint(f) for f in E)
    assert not any(hit(set(t)) for t in combinations(vertices,6))
    cv = [set(t) for t in combinations(vertices,7) if hit(set(t))]
    assert len(cv)==350
    uv=[v for v in vertices if deg[v]<3]
    masks={p:sum(1<<i for i,t in enumerate(cv) if not t.isdisjoint(p))
           for p in combinations(uv,2) if not any(set(p)<=set(f) for f in E)}
    tested=set()
    for s in combinations(uv,6):
        for m in matching(s):
            if not all(p in masks for p in m):
                continue
            a,b,c=m
            assert masks[a]&masks[b]&masks[c], m
            tested.add(m)

    # Independent order. Choose three disjoint pairs, then choose an
    # endpoint of each pair. Cover all remaining edges by recursion.
    @cache
    def tau(F):
        if not F:
            return 0
        return 1+min(tau(tuple(f for f in F if v not in f)) for v in F[0])
    assert tau(tuple(E))==7
    pairs=[(x,y) for x,y in combinations(vertices,2)
           if all(sum(v in f for f in E)<3 for v in (x,y))
           and not any(x in f and y in f for f in E)]
    total=0
    for a,b,c in combinations(pairs,3):
        if len(set(a+b+c))<6:
            continue
        assert any(tau(tuple(f for f in E if x not in f and y not in f and z not in f))<=4
                   for x in a for y in b for z in c)
        tested.remove((a,b,c))
        total+=1
    assert not tested and total==7233
    print("minimum covers",len(cv),"matchings",total,"unresolved",len(tested))

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for E in (M,glue(3,1),glue(1,3)):
        check(E)
    print("equality PASS")
