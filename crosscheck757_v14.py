"""Second verification of draft 14, Section 7. Based on crosscheck757_v13, no symmetry reduction.
Enumerate all labeled traces and every partition of the two-point traces.
Recheck individual subsets for any final survivors. Recompute the first forced pair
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

def test(E,extra=()):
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
    need=13*tau(allmask)
    if need<bound:return "strict"
    N={x for x in border if 13*tau(allmask&~hit[x])<bound}
    bonus=(0,5,7,8,9)[min(4,len(N))]
    if need<bound+bonus:return "strict"
    if need!=bound+bonus or not extra:return False
    # Equality needs the full number of residual components.
    if len(border)==4 and N==border:
        for e in extra:
            # Two specified leaves in a single edge force its third
            # point to be the joint, of residual degree two.
            if len(e&border)!=2:continue
            if all(hit[x].bit_count()==2 for x in e&border):
                z,=e-border
                if z not in used:  # good, hence degree three in H
                    return "A"
    return False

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
    for i in range(len(E)):
        res=test(E[:i]+E[i+1:],[E[i]])
        if res:
            stats[res]+=1
            return
    for i,j in combinations(range(len(E)),2):
        res=test([e for a,e in enumerate(E) if a!=i and a!=j],[E[i],E[j]])
        if res:
            stats[res]+=1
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
assert stats==Counter(traces=539,graphs=3140,sparse=1940,whole=1179,A=12,claw=3800,strict=18)

# Second method: compute optima with prescribed vertices by dynamic
# programming. Use independent vertex labels, including both orientations
# at each leaf, and reconstruct the core directly from the atom triples.
from equality757_v6 import M,glue
from functools import cache
atomU="014 025 123 067 689 784 795"
atomL="012 345 678 036 914 925 907"
atomT="012 345 678 036 914 927 958"
atomR="012 034 056 135 278 479 689"

def integer_edges(raw):
    return [tuple(map(int,t)) for t in raw.split()]

def engine(edges):
    vertex=sorted(set().union(*edges))
    index={t:sum(1<<j for j,f in enumerate(edges) if t in f) for t in vertex}
    full=(1<<len(edges))-1
    @cache
    def cost(bits):
        if not bits:return 0
        edge=edges[(bits&-bits).bit_length()-1]
        return 1+min(cost(bits&~index[t]) for t in edge)
    opt=cost(full)
    def can(*demands):
        for seq in product(*demands):
            bits=full
            selected=set(seq)
            for t in selected:bits&=~index[t]
            if len(selected)+cost(bits)==opt:return True
        return False
    low=[t for t in vertex if index[t].bit_count()<=2]
    ps=[p for p in combinations(low,2) if not index[p[0]]&index[p[1]]]
    return vertex,low,ps,can,opt

def terminal_check(edges,ports):
    V,W,ps,can,opt=engine(edges)
    assert 15*opt==3*len(V)+4*len(edges)+2
    bad=[]
    for a,b in combinations(ps,2):
        if set(a)&set(b):continue
        misses=[v for v in W if v not in a+b and not can((v,),a,b)]
        assert len(misses)<=1
        if not misses:continue
        for f in ports:
            assert sum(can((t,),a,b) for t in f)>=2
        bad.append((a,b,misses[0]))
    for (a,b,t),(g,h,u) in combinations(bad,2):
        if len(set(a+b+g+h+(t,u)))==10:assert can(a,b,g,h)
    return len(bad)

assert [terminal_check(integer_edges(raw),integer_edges(ports))
        for raw,ports in [('012',''),(atomU,'123'),(atomL,'012 345 678'),
                          (atomT,'012 345 678'),(atomR,'')]]==[0,22,34,48,33]
for e in (M,glue(3,1),glue(1,3)):assert terminal_check(e,[])==4
print('terminal crosscheck PASS')

def side(raw,k,rev):
    z={'012':'0',atomU:'3',atomL:'8'}[raw]
    triples=raw.split()
    ends=list(next(e for e in triples if z in e).replace(z,''))
    if rev:ends.reverse()
    def rename(x):
        return 99 if x==z else int(x)+k
    return [tuple(map(rename,f)) for f in triples],list(map(rename,ends))

def test_core(a,b,r,s):
    left,u=side(a,10,r)
    right,v=side(b,30,s)
    E=left+right+[(0,1,2),(1,u[0],v[0]),(2,u[1],v[1])]
    V,W,ps,can,opt=engine(E)
    assert 13*opt==3*len(V)+3*len(E)
    assert [t for t in V if not can((0,),(t,))]==[1,2]
    misses=0
    for x,y in combinations(ps,2):
        if set(x)&set(y):continue
        assert can(x,y)
        if 0 in x+y:continue
        for h in ps:
            if 0 not in h or set(h)&set(x+y):continue
            if can(x,y,h):continue
            misses+=1
            assert any(any(set(f)==set(p) for f in E)
                       and any(set(f)==set(x+y+h)-set(p) for f in E)
                       for p in product(x,y,h))
    return misses

for i,a in enumerate((atomU,atomL)):
    for b in ('012',atomU,atomL)[:i+2]:
        for r,s in product([0,1],repeat=2):
            assert test_core(a,b,r,s)==(2 if b=='012' else 0)
print('20 oriented cores PASS')
print('crosscheck PASS')
