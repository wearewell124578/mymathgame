"""Recheck all positive exclusions in check757_v11b.py.
Uses block bitmasks and independently computes transversal numbers via a
set-cover dynamic program on subsets of edges. The search is shared.
"""
import check757_v11b as v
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
        return 10005*opt(u)
    always=set(good)
    for x in hit:
        if hit[x].bit_count()==1:
            always.add(x)
    fixed=sum(1<<j for j,x in enumerate(boundary) if x in always)
    ext=(1<<len(boundary))-1
    base=2331*(len(hit)-len(boundary))+2299*len(E)+713
    if base-713*len(boundary)>=price(0):return True
    for part in parts(ext,fixed):
        if any(g.bit_count()==2 for g in part):continue
        singles=sum(g for g in part if g.bit_count()==1)
        if singles&fixed:continue
        real=[g for g in part if g.bit_count()>1]
        start=base-713*len(real)+2331*singles.bit_count()
        if start>=price(0):continue
        for flag in range(1<<len(real)):
            high=[g for j,g in enumerate(real) if flag>>j&1]
            low=[g for g in real if g not in high]
            total["cases"]+=1
            c=start+3917*len(high)
            # Iterate until the forced unavailability lower bound stabilizes.
            while c<price(0):
                if any(price(x)<=c for x in bits(sum(low))):break
                if any(price(x+y)<=c for j,g in enumerate(low) for h in low[:j]
                       for x in bits(g) for y in bits(h)):break
                new=start
                for g in high:
                    n=sum(price(x)<=c for x in bits(g))
                    new+=(3917,3917,5375,6120)[min(n,3)]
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
# An independent check of trace coverage. Generate all labeled
# subsets of pair/triple traces, with no canonical-generation rules.
def check_traces():
    from itertools import combinations, permutations
    L=set(range(1,7))
    arms={frozenset((i,i+1)) for i in (1,3,5)}
    options=[frozenset(e) for k in (2,3) for e in combinations(L,k)
             if all(not a.issubset(e) for a in arms)]
    triples=[e for e in options if len(e)==3]
    assert len(options)==20 and len(triples)==8
    orbits={}
    for tr in v.traces():
        assert all(sum(x in t for t in tr)==2 for x in L)
        for perm in permutations(range(1,7)):
            def apply(e):
                return frozenset(perm[x-1] for x in e)
            if {apply(a) for a in arms}!=arms:continue
            T=frozenset(apply(t) for t in tr if len(t)>1)
            assert orbits.setdefault(T,tr)==tr
            if v.fork(tr):
                # The two degree-two vertices form one arm and
                # their two sets of neighbors are the other arms.
                nb={x:set().union(*(t-{x} for t in T if x in t)) for x in L}
                mid=frozenset(x for x in L if len(nb[x])==2)
                assert len(T)==4 and mid in arms
                assert {frozenset(nb[x]) for x in mid}==arms-{mid}
    printed=len(orbits)
    for m in range(7):
        for A in combinations(options,m):
            if any(len(a&b)>1 for a,b in combinations(A,2)):continue
            if any(sum(x in t for t in A)>2 for x in L):continue
            if any(len(t)==3 and L-t in A for t in A):continue
            if any(all(len(t&a)<2 for a in A) for t in triples):continue
            del orbits[frozenset(A)]
    assert not orbits
    print("covered labeled traces",printed,flush=True)

# Verify the two extra pruning rules on every use, including the
# claim that the surviving neighborhood forces a different inner edge.
record_original=v.record
def audit_shape(M,H,stats):
    V=set().union(*H)
    N={x:set().union(*(e for e in H if x in e))-{x} for x in V}
    assert len(N[0])==6 and all(len(N[x])==6 for x in N[0])
    deep={0}|(N[0]-M)
    known=deep|set().union(*(N[x] for x in deep))
    if any(set(e)<=N[0] for e in H):
        promoted=known|{x for x in V-known if len(N[x]&known)>=4
                       and len(N[x])==4}
        # More generally the point may already be saturated.
        for i,f in enumerate(H):
            for g in H[:i]:
                q=set(f)&set(g)
                if len(q)==1 and (set(f)|set(g))-q<=known:
                    promoted.update(q)
        if any(N[x]<=promoted for x in M):
            total["relabel"]+=1
        else:
            total["extra"]+=1
            old=v.excluded
            def audit(E,G):
                assert set(G)<=promoted
                return old(E,G)
            v.excluded=audit
            try:record_original(M,H,stats)
            finally:v.excluded=old
            return
    else:
        assert any(set(f)<=N[x] for x in deep-{0} for f in H)
        total["reroot"]+=1
    record_original(M,H,stats)

v.record=audit_shape
check_traces()
v.main()
print(total)
assert total["confirmed"]==31844
assert (total['reroot'],total['relabel'],total['extra'])==(326,56,73)
print('crosscheck PASS')
