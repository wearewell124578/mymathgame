"""Second verification of Section 6. No shared code, no symmetry reduction.
Enumerate all labeled traces and every partition of the two-point traces.
Use only the whole-family sparsity check. Recompute the first forced pair
after every addition. Test covers by dynamic programming on edge masks.
"""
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

def test(E):
    if len(E)<4:return False
    used=set.union(*E)
    hit={x:sum(1<<i for i,e in enumerate(E) if x in e) for x in used}
    border={x for x in used if hit[x].bit_count()!=3}
    bound=3*(len(used)-len(border)+len(E))+1-len(border)//3
    @lru_cache(None)
    def tau(mask):
        if mask==0:return 0
        i=mask.bit_length()-1
        return min(1+tau(mask&~hit[x]) for x in E[i])
    allmask=(1<<len(E))-1
    if 13*tau(allmask)<=bound:return True
    n=sum(tau(allmask&~hit[x])<=bound//13 for x in border)
    bonus=0 if n==0 else 5 if n==1 else 7 if n==2 else 8
    return 13*tau(allmask)<=bound+bonus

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
    if test(E):
        stats['whole']+=1
        return
    if forced:
        a,b=max(forced)
        for x in sorted((V|{max(V)+1})-nb[a]-nb[b]-{a,b}):
            if x not in V or len(nb[x])<6:verify(E+[{a,b,x}])
        return
    if any(test(E[:i]+E[i+1:]) for i in range(len(E))):
        stats['subset']+=1
        return
    # For a remaining short case, check (1) directly for all subsets.
    for n in range(5,len(E)):
        for F in combinations(E,n):
            if len(set.union(*F))<n+2:
                stats['sparse subset']+=1
                return
    raise AssertionError(E)

for F in labeled():
    stats['traces']+=1
    for split in partitions([f for f in F if len(f)==2]):
        E=star+[f for f in F if len(f)==3]
        for i,block in enumerate(split,7):
            E.extend([p|{i} for p in block])
        stats['graphs']+=1
        verify(E)
print(dict(stats))
assert stats==Counter(traces=539, graphs=3140, sparse=1624, whole=1095, claw=3264, subset=6)
print('crosscheck PASS')
