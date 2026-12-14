"""A finite clique check for the two-colour packing lemma. Python 3.10+, no solver."""
from itertools import combinations, product
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
assert __debug__
CENTER=(0,1)
FIXED={(0,2),(0,3),(1,4),(1,5)}
def external_vertices(s):
    # First occurrence of each external vertex is numbered consecutively.
    # A vertex may reappear just once, with a different internal neighbour.
    def rec(t,hi):
        j=len(t)
        if j==len(s):
            yield t
            return
        for x in range(6,hi):
            if t.count(x)==1 and s[t.index(x)]!=s[j]:
                yield from rec(t+(x,),hi)
        yield from rec(t+(hi,),hi+1)
    yield from rec((),6)

def patterns(k,internal):
    # k other edges, with zero or one additional internal edge.
    # The centres and the two neighbours on each side can be interchanged.
    for edge in ([(0,4),(2,3),(2,4)] if internal else [()]):
        for counts in product(range(2),range(2),range(3),range(3),range(3),range(3)):
            if sum(counts)!=k-internal:continue
            if any(counts[i]+(i<2)>=2 for i in edge):continue
            if not internal:
                a,b,c,d,e,f=counts
                if c<d or e<f or (a,c,d)<(b,e,f):continue
            s=tuple(i for i,m in enumerate(counts) for _ in range(m))
            for t in external_vertices(s):
                yield (CENTER,)+((edge,) if edge else ())+tuple(zip(s,t))

def possible(E,stats):
    # B need only contain the fixed edges and those creating a contact.
    # A fixed site outside the clique may be a root. Its other edges do not matter.
    n=1+max(max(e) for e in E)
    maxloss=len(E)-8
    contacts=list(combinations(range(len(E)),2))
    def rec(B):
        stats['nodes']+=1
        N=[{i} for i in range(n)]
        for a,b in B:
            N[a].add(b);N[b].add(a)
        cover=[N[a]|N[b] for a,b in E]
        for j,(a,b) in enumerate(E):
            loss=2*len(N[a]&N[b])
            if loss>maxloss:return False
            for i,(c,d) in enumerate(E):
                if i!=j and c in cover[j] and d in cover[j]:
                    loss+=1
                    if loss>maxloss:return False
        req=None
        for i,j in contacts:
            if cover[i].intersection(E[j]):continue
            opts=[]
            for a,b in product(E[i],E[j]):
                if a>b:a,b=b,a
                if a<2 or len(N[a])==3 or len(N[b])==3 or (a,b) in E:continue
                if any(N[x]&N[b] for x in N[a]):continue
                opts.append((a,b))
            if not opts:return False
            if req is None or len(opts)<len(req):req=opts
            if len(req)==1:break
        if req is None:return True
        return any(rec(B|{e}) for e in req)
    return rec(FIXED)

def clock(n,s):
    win={i:{(i+d)%n for d in range(-s,s+1)} for i in range(n)}
    odd={i:{(i+d)%n for d in range(-s,s+1) if (d+s)%2} for i in range(n)}
    @lru_cache(None)
    def prob(T):
        if not T:return F(1)
        U=set.union(*(win[i] for i in T))
        return sum((prob(tuple(i for i in T if z not in win[i])) for z in U
                    if all(z not in win[i] or z in odd[i] for i in T)),F(0))/len(U)
    return prob((0,3)),prob((0,3,6))

def layers(k):
    n=11
    V=[[(2**k)*(2**(k+1)+1)**j for j in range(n)]]
    triples=set()
    for _ in range(k):
        U=V[-1];W=[None]*n
        for i in range(n):
            a,b=U[i],U[(i+1)%n]
            assert (a+b)%2==0
            W[(3*i)%n]=(a+b)//2
            triples.add((min(a,b),(a+b)//2,max(a,b)))
        V.append(W)
    Z=set().union(*V)
    assert len(Z)==n*(k+1)
    assert len({a+b for a,b in combinations(Z,2)})==len(Z)*(len(Z)-1)//2
    assert {(a,(a+b)//2,b) for a,b in combinations(sorted(Z),2)
            if (a+b)%2==0 and (a+b)//2 in Z}==triples
    assert len(triples)==n*k
    assert all(len(set(e)&set(f))<=1 for e,f in combinations(triples,2))
    take={0,3,5,8}
    assert all((i+1)%n not in take for i in take)
    active={i for i in range(n) if 3*i%n in take}
    assert active=={0,1,9,10}
    assert all(i in {1,10} or (i+1)%n in {1,10} for i in active)
    print('Integer layers',k+1,'N',len(Z),'m',len(triples))

if __name__=='__main__':
    for k,r,expected in [(7,0,1621),(8,0,3449),(8,1,3178)]:
        counts=Counter()
        for E in patterns(k,r):
            counts['patterns']+=1
            assert len(set(E))==k+1 and all(a<b for a,b in E)
            assert max(Counter(u for e in E for u in e).values())<=2
            assert not possible(E,counts),E
        assert counts['patterns']==expected
        print('other pairs',k,'internal',r,'patterns',counts['patterns'],
              'nodes',counts['nodes'],'possible 0',flush=True)
    vals=[clock(11,s) for s in range(1,6)]
    assert vals==[(F(1,9),F(1,27)),(F(1,10),F(1,55)),(F(3,35),0),(F(8,99),0),(F(1,11),0)]
    assert max(q-t/2 for q,t in vals)==F(5,54)
    print('Clock saving <=',max(q-t/2 for q,t in vals),'per site')
    layers(12)
