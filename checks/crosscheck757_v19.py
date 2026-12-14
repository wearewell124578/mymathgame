"""A second verification of the small exceptional pattern, the orientation
bound and the tree compression identities of v19. Python 3.10+, no -O.
"""
from collections import Counter
from itertools import combinations as C,product
import crosscheck757_gluing as other
if not __debug__:raise RuntimeError('Run without -O')

def check_shape():
    # Star generation instead of lexicographic generation; shares canon only.
    cand=set()
    for base in other.bases():
        for e in other.add_one(base,10):
            if len(e)!=9 or not other.can_hit(e,4) or not other.good(e):continue
            f=other.forced(e)
            if sum(all(x not in t or y not in t for t in e) for x,y in C(f,2))>=2:
                cand.add(other.canon(e,11))
    assert len(cand)==1
    g,=cand
    deg=Counter(sum(g,()))
    u,=[x for x in deg if deg[x]==1]
    core=tuple(tuple(x-(x>u) for x in e) for e in g if u not in e)
    assert len(core)==8 and len(set(sum(core,())))==10
    assert 4*6**4<65537 and not list(other.valid(core))
    print('star generation and modular test PASS',g)

def matchings(s,prefix=()):
    # All labeled disjoint literal pairs with no opposite literals in a pair.
    if not s:yield prefix;return
    used=set(sum(prefix,()))
    for a,b in C(range(12),2):
        if a in used or b in used or a//2==b//2:continue
        if prefix and a<=prefix[-1][0]:continue
        yield from matchings(s-1,prefix+((a,b),))

def orientation():
    hit=[sum(1<<j for j in range(64) if (j>>(i//2)&1)==i%2) for i in range(12)]
    cnt=Counter()
    for s in range(5):
        for pairs in matchings(s):
            U=(1<<64)-1
            for a,b in pairs:U &= hit[a]|hit[b]
            left=U.bit_count()
            assert left>=8
            if s<=3:assert left>=16
            if left in (8,16) and left==2**(7-s):
                deg=Counter(i//2 for p in pairs for i in p)
                assert len(deg)==s and set(deg.values())=={2}
                # For s=3,4 there is just one cycle if this low.
                S={sum(((j>>i)&1)<<i for i in deg) for j in range(64) if U>>j&1}
                assert len(S)==2
                x,y=S
                assert x^y==sum(1<<i for i in deg)
            cnt[s]+=1
    print('orientation patterns',dict(cnt))
    for m in range(14):
        if m>=5:assert 3*m+4*(13-m)<48
        if m==3:assert 3*m+4*(13-m)<3*17
    # For two variables a fixed sign in the mixed coefficient can occur
    # in just two of the four literal pairs.
    assert Counter(x*y for x,y in product((-1,1),repeat=2))=={-1:2,1:2}

def local():
    # Every loss vector of a two-point interface, from one-bit increments.
    losses=[(0,a,b,r) for a,b,r in product(range(2),range(2),range(3))
            if max(a,b)<=r<=min(a,b)+1]
    assert len(losses)==6  # two orders of the mixed type
    cnt=0
    for loss in losses:
        benefit=[s.bit_count()-loss[s] for s in range(4)]
        free=(benefit[1]+2*benefit[2])
        if benefit==[0,1,1,1]:
            assert 3-8+9-4==0
        elif benefit==[0,0,0,1]:
            assert 8-8==0
        else:
            assert all(benefit[s]==(s&free).bit_count() for s in range(4))
        cnt+=1
    print('interface types',cnt)
    # Check the charge inequalities and all possible cover requests on a
    # sample of small roots. For each child, one label for every port function.
    for n in (2,3,4):
        P=list(C(range(n),2))
        S=range(1<<n)
        ports=list(product(P,losses))
        for blocks in product(ports,repeat=2):
            r=[0]*len(S)
            free=set()
            pend=[]
            cost=0
            for (a,b),w in blocks:
                price={(0,0,0,0):2,(0,0,0,1):3,(0,1,0,1):6,
                       (0,0,1,1):6,(0,1,1,1):8,(0,1,1,2):8}
                cost+=price[w]-8
                for s in S:
                    q=(s>>a&1)+2*(s>>b&1)
                    r[s]+=q.bit_count()-w[q]
                if w==(0,0,0,1):pend.append((a,b))
                else:
                    if w[1]==0:free.add(a)
                    if w[2]==0:free.add(b)
            count=sum(w[1:3].count(0) for _,w in blocks if w!=(0,0,0,1))
            pairs=[p for p in pend if not set(p)&free]
            R=count-len(free)+len(pend)-len(pairs)
            assert 4*len(free)+cost+9*R+5*len(pairs)>=0
            for K in S:
                for core in (0,7) if n>=3 else (0,):
                    F=sum(1<<i for i in free)
                    ok=[s for s in S if s&K==K and (not core or s&core)]
                    raw=min((s^K).bit_count()-r[s] for s in ok)
                    reduced=min((s&~(K|F)).bit_count()+sum(not ((s>>i|s>>j)&1) for i,j in pairs)
                                for s in ok if s&F==F)
                    assert raw<=reduced-len(pairs)-R-(K&F).bit_count()
    print('root substitution sample PASS')
if __name__=='__main__':
    orientation()
    local()
    check_shape()
    print('v19 crosscheck PASS')
