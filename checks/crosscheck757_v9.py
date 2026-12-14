"""Recheck all positive exclusions in check757_v9.py.
Uses block bitmasks and independently computes transversal numbers via a
set-cover dynamic program on subsets of edges. The search is shared.
"""
import check757_v9 as v
from functools import cache
from collections import Counter
total=Counter()

def bits(s):
    while s:
        b=s&-s
        yield b
        s-=b

def parts(s,fixed):
    if not s:
        yield ()
        return
    b=s&-s
    rem=s-b
    t=rem
    while True:
        if t.bit_count()>=2 or (t==0 and not b&fixed):
            for tail in parts(rem-t,fixed):yield (t+b,)+tail
        if not t:break
        t=(t-1)&rem

def verify(E,good):
    hit={x:sum(1<<i for i,e in enumerate(E) if x in e)
         for x in set().union(*E)}
    boundary=[x for x,a in hit.items() if a.bit_count()<3]
    idx=list(map(hit.get,boundary))
    full=(1<<len(E))-1
    @cache
    def opt(uncovered):
        if not uncovered:return 0
        e=E[uncovered.bit_length()-1]
        return 1+min(opt(uncovered&~hit[x]) for x in e)
    @cache
    def price(mask):
        u=full
        for bit in bits(mask):u&=~idx[bit.bit_length()-1]
        return 885*opt(u)
    always=set(good)
    for x in hit:
        if hit[x].bit_count()==1:
            always.add(x)
    fixed=sum(1<<j for j,x in enumerate(boundary) if x in always)
    ext=(1<<len(boundary))-1
    base=207*(len(hit)-len(boundary))+203*len(E)+61
    if base-61*len(boundary)>=price(0):return True
    for part in parts(ext,fixed):
        if any(g.bit_count()==2 for g in part):continue
        singles=sum(g for g in part if g.bit_count()==1)
        if singles&fixed:continue
        real=[g for g in part if g.bit_count()>1]
        start=base-61*len(real)+207*singles.bit_count()
        if start>=price(0):continue
        for flag in range(1<<len(real)):
            high=[g for j,g in enumerate(real) if flag>>j&1]
            low=[g for g in real if g not in high]
            total["cases"]+=1
            c=start+349*len(high)
            # Iterate until the forced unavailability lower bound stabilizes.
            while c<price(0):
                if any(price(x)<=c for x in bits(sum(low))):break
                if any(price(x+y)<=c for j,g in enumerate(low) for h in low[:j]
                       for x in bits(g) for y in bits(h)):break
                new=start
                for g in high:
                    n=sum(price(x)<=c for x in bits(g))
                    new+=(349,349,475,540)[min(n,3)]
                if new<=c:return False
                c=new
    return True

original=v.excluded
def compare(E,good):
    value=original(E,good)
    if value:
        assert verify(E,good),(E,good)
        total["confirmed"]+=1
    return value
v.excluded=compare
# Audit the surviving neighborhoods without using the numbering in record().
# For a root with an internal edge and rho < 6, exactly 5-rho vertices of
# that edge are deep. For rho=3 its remaining deep neighbor has no internal
# edge. Check this locally and use it as a necessary condition on rerooting.
record_original=v.record
def audit_shape(M,H,stats):
    from itertools import combinations
    V=set().union(*H)
    N={x:set().union(*(e for e in H if x in e))-{x} for x in V}
    sat={x for x in V if len(N[x])==6}
    edges=set(map(frozenset,H))
    trip={x:[e for e in edges if e<=N[x]] for x in V}
    deep={0}|(N[0]-M)
    assert deep|M<=sat
    total["shapes"]+=1
    if trip[0]:
        e,=trip[0]
        assert len(deep&e)==5-len(M)
        if len(M)==3:
            z,=N[0]&deep-e
            for U in combinations(N[z],3):
                # Either some vertex of U has all its edges listed or
                # a pair in U already occurs together in another edge.
                assert frozenset(U) not in edges
                assert sat.intersection(U) or any(len(g.intersection(U))>=2 for g in edges)
        if len(M)<5:
            # Color unknown neighbors of the deep vertices. All are good.
            known=set().union(*(N[x] for x in deep))|deep
            optional=sorted(known-deep-M)
            for mask in range(1<<len(optional)):
                S=deep|{x for i,x in enumerate(optional) if mask>>i&1}
                good=S|set().union(*(N[x] for x in S))
                if any(N[x]<=good for x in known-S if x in sat):
                    continue
                def feasible(x):
                    if not trip[x]:
                        return True
                    a=6-len(S&N[x])
                    if a not in (3,4,5) or len(trip[x])!=1:
                        return False
                    f,=trip[x]
                    if len(f&S)!=5-a:
                        return False
                    return a!=3 or not any(trip[y] for y in (S&N[x])-f)
                assert not all(feasible(x) for x in deep),(M,H,S)
            total["small_triangle"]+=1
    else:
        assert len(M) in (4,5)
        other=deep-{0}
        if len(other)==2 and any(other<=f for f in edges):
            assert any(0 in f for y in other for f in trip[y])
        else:
            assert all(trip[y] for y in other)
    record_original(M,H,stats)

v.record=audit_shape
v.main()
print(total)
assert total["confirmed"]==27426
assert total['shapes']==455 and total['small_triangle']==41
print('crosscheck PASS')
