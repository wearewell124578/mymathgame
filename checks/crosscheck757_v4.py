"""Second check of the 165 local exclusions. Run beside check757_v4.py.
This reuses trace generation, but verifies positive exclusion decisions
with different set-partition and exact minimum transversal algorithms.
Use --next for the conditional reduction in Section 8.
It does not verify the graph-theoretic arguments in the manuscript.
"""
from collections import Counter
from functools import cache
import check757_v4 as v
if v.NEXT:
    a,b,w,unit,low,high = 1470,1665,705,6720,2115,3585
else:
    a,b,w,unit,low,high = 1815,2055,870,8295,2610,4425
assert (a,b,w,unit,low,high) == (v.A,v.B,v.W,v.T,v.L,v.D)
total=Counter()
def parts(V):
    if not V:
        yield ()
    else:
        a=V&-V; rest=V^a
        sub=rest
        while True:
            for other in parts(rest^sub):
                yield (sub|a,)+other
            if sub==0:break
            sub=(sub-1)&rest
def bits(i):
    while i:
        a=i&-i
        yield a
        i^=a
def verify(edges):
    masks=[sum(1<<x for x in e) for e in edges]
    occ=Counter(t for mask in masks for t in bits(mask))
    ext=sum(x for x in occ if occ[x]<3)
    p=len(occ)-ext.bit_count()
    @cache
    def opt(unhit):
        if not unhit:return 0
        pivot=unhit[0]
        return 1+min(opt(tuple(u for u in unhit if not u&x)) for x in bits(pivot))
    @cache
    def tau(S):
        return opt(tuple(u for u in masks if not u&S))
    for part in parts(ext):
        cost=a*p+b*len(edges)-(len(part)-1)*w
        if cost>=unit*tau(0):continue
        for assignment in range(1<<len(part)):
            total["labels"]+=1
            val=cost+assignment.bit_count()*low
            if val>=unit*tau(0): continue
            light=[g for j,g in enumerate(part) if assignment&(1<<j)==0]
            unusable=sum(x for x in bits(ext) if unit*tau(x)<=val)
            if unusable & sum(light):continue
            choices=[(x|y) for i,g in enumerate(light) for h in light[:i] for x in bits(g) for y in bits(h)]
            if any(val>=unit*tau(c) for c in choices):continue
            if val+high-low>=unit*tau(0) and any((g&unusable&e).bit_count()>=2 for e in masks for g in part if g not in light):continue
            return False
    return True
original=v.excluded
def compare(E):
    out=original(E)
    if out:
        assert verify(E), E
        total["confirmed"]+=1
    return out
v.excluded=compare
v.main()
print(total)
assert total["confirmed"]==165
