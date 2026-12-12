"""Erdos #757 v16. Independent labeled enumeration adapted from v13.
No imports from the primary check. No trace quotient. Python 3.10+, no -O.
"""
from itertools import permutations
from itertools import combinations,product
from collections import Counter
from functools import lru_cache

if not __debug__:raise RuntimeError("Run without -O")
arms=[{1,2},{3,4},{5,6}]
star=[a|{0} for a in arms]
triples=list(map(set,product(*arms)))
options=triples+[set(p) for p in combinations(range(1,7),2) if set(p) not in arms]
stats=Counter()

def labeled():
    for n in range(7):
        for F in combinations(options,n):
            if any(sum(x in f for f in F)>2 for x in range(1,7)):continue
            if any(len(f&g)>1 for f,g in combinations(F,2)):continue
            if any(len(f)==3 and len(g)==3 and not f&g
                   for f,g in combinations(F,2)):continue
            if all(any(len(t&f)>1 for f in F) for t in triples):yield F

def partitions(pairs):
    if not pairs:
        yield []
        return
    for size in (0,1,2):
        for sub in combinations(pairs[1:],size):
            block=[pairs[0],*sub]
            if len(set.union(*block))<2*len(block):continue
            for tail in partitions([p for p in pairs if p not in block]):
                yield [block]+tail

def allowed(F):
    vertices=set().union(*F)
    mask={x:sum(1<<j for j,e in enumerate(F) if x in e) for x in vertices}
    D=[x for x in mask if mask[x].bit_count()<3]
    base=12*(len(vertices)-len(D))+11*len(F)+3-3*(len(D)//3)
    @lru_cache(None)
    def cost(bits):
        if not bits:return 0
        return 1+min(cost(bits&~mask[x]) for x in F[bits.bit_length()-1])
    allbits=(1<<len(F))-1
    blocked={x for x in D if cost(allbits&~mask[x])<=base//50}
    bound=base+(0,20,27,31,34)[min(4,len(blocked))]-50*cost(allbits)
    return bound,base,set(D),blocked

# Test a full orbit of a listed residual pattern and recheck its witness.
def example(E):
    for p in permutations(arms):
        for q in product(*[list(permutations(a)) for a in p]):
            labels=(0,)+sum(q,())
            for ext in permutations(range(7,max(set.union(*E))+1)):
                tr=dict(enumerate(labels+ext))
                def f(edge):return frozenset(tr[x] for x in edge)
                def seq(s):return [f(map(int,pair)) for pair in s.split()]
                s=seq('012 034 056 235')
                if len(E)==7:
                    Z=s+seq('246 367 458')
                    if set(Z)==set(map(frozenset,E)):
                        assert allowed(Z[:-1])==(-2,114,f((1,4,5,7)),f((1,4,5,7)))
                        return 'A'
                elif len(E)==8:
                    Z=s+seq('137 457 468 789')
                    if set(Z)==set(map(frozenset,E)):
                        assert allowed(Z[1:])==(-1,122,f((0,1,2,6,8,9)),f((6,8)))
                        return 'B'
                elif len(E)==10:
                    Z=s+seq('137 458 469')+[f((2,7,10)),f((6,8,11))]
                    if set(Z+[f((8,9,max(tr) if 12 in tr else 10))])==set(map(frozenset,E)):
                        assert allowed(Z)==(-1,168,f((1,7,8,9,10,11)),f((1,7,8)))
                        return 'C'
    raise AssertionError(E)

def verify(E):
    V=set.union(*E)
    if len(V)<len(E)+2:
        stats['sparse']+=1
        return
    nb={x:set().union(*(e-{x} for e in E if x in e)) for x in V}
    assert all(len(nb[x])==2*sum(x in e for e in E)<=6 for x in V)
    forced=set()
    for u in range(7):
        if len(nb[u])<6:continue
        for a,b,c in combinations(sorted(nb[u]),3):
            if a in nb[b] or b in nb[c] or c in nb[a]:continue
            free=tuple(t for t in (a,b,c) if len(nb[t])<6)
            if len(free)<2:
                stats['claw']+=1
                return
            if len(free)==2:forced.add(free)
    if allowed(E)[0]>=0:
        stats['whole']+=1
        return
    if forced:
        a,b=max(forced)
        for x in sorted((V|{max(V)+1})-nb[a]-nb[b]-{a,b}):
            if x not in V or len(nb[x])<6:verify(E+[{a,b,x}])
        return
    if any(allowed(list(F))[0]>=0 for j in (len(E)-1,len(E)-2) if j>=4 for F in combinations(E,j)):
        stats['subset']+=1
        return
    # For a remaining short case, check (1) directly for all subsets.
    for n in range(5,len(E)):
        for F in combinations(E,n):
            if len(set.union(*F))<n+2:
                stats['sparse subset']+=1
                return
    stats[example(E)]+=1

for F in labeled():
    stats['traces']+=1
    for split in partitions([f for f in F if len(f)==2]):
        E=star+[f for f in F if len(f)==3]
        for i,block in enumerate(split,7):
            E.extend([p|{i} for p in block])
        stats['graphs']+=1
        verify(E)
print(dict(stats))
assert stats==Counter(traces=539,graphs=3140,sparse=1940,whole=1179,A=12,claw=3800,subset=18)
for c,raw in [('B',[(1,3,7),(4,5,7),(4,6,8),(7,8,9)]),
              ('C',[(1,3,7),(4,5,8),(4,6,9),(2,7,10),(6,8,11),(8,9,10)]),
              ('C',[(1,3,7),(4,5,8),(4,6,9),(2,7,10),(6,8,11),(8,9,12)])]:
    assert example(star+[{2,3,5}]+list(map(set,raw)))==c
print('crosscheck PASS')
