"""Small checks of Sections 7-8; not an exhaustive proof for arbitrary kernels."""
if not __debug__:raise SystemExit("Run without -O")
from itertools import combinations
def regular6():
    def rec(i,ds,edges):
        if i==6:
            yield edges
            return
        for sub in combinations([v for v in range(i+1,6) if ds[v]<3],3-ds[i]):
            d=ds[:]
            for v in sub:d[v]+=1
            yield from rec(i+1,d,edges+[(i,v) for v in sub])
    yield from rec(0,[0]*6,[])
def has_match(edges,uncovered):
    loc={}
    def dfs(v,visited):
        for e in edges:
            if v not in e or e in visited:continue
            visited.add(e)
            if e not in loc or dfs(loc[e],visited):
                loc[e]=v
                return True
        return False
    return all(dfs(v,set()) for v in uncovered)
total=triples=pairs=0
for g in regular6():
    total+=1
    V=set(range(6))
    for D in combinations(g,3):
        h=set(g)-set(D)
        lost=set.intersection(*map(set,D))
        assert has_match(h,V)==(not lost)
        if lost:assert has_match(h,V-lost)
        triples+=1
    for e in g:
        h={b for b in g if not set(b)&set(e)}
        assert has_match(h,V-set(e))
        pairs+=1
assert (total,triples,pairs)==(70,5880,630)
print('Cubic kernel sanity:',total,triples,pairs)
# Probe the ends and midpoint of the feasible edge-count intervals.
from fractions import Fraction as F
for r in range(10,601):
    for l in range(r%2,r+1,2):
        z=int(l==1)
        if z:assert F(-r+3*l+12,54*(r+l))<=F(1,108)
        max22=l if l==r else max(0,l-1)
        min22=max(0,(5*l-3*r)//2)
        for e in set((min22,min22+1,(min22+max22)//2,max22-1,max22)):
            if not min22<=e<=max22:continue
            t=e+(3*r-5*l)//2
            m=r//2-1 if l==r else (e+1)//2
            if m and l-2*m==1:m-=1
            assert 14*(3*r-5*l+22*m-22*z)>=6*(e+t)
            if l*3>=2*r:assert r-3*l+12*m-12*z>=0
            if not z and l!=r:assert 4*m>=5*l-3*r
assert 11*(99*3125+154*14)==3426841
print("Degree estimates: PASS")
