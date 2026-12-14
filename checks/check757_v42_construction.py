"""Erdos 757, draft 42. Self-contained integer checks for interlocking O and M blocks."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from collections import Counter
from functools import lru_cache

O = (0,49,75,83,98,101,117,119,121,159,269)
M = (0,136,200,243,246,249,272,286,298,323,400,528,596,1056)
A,B,C,D = 136,596,528,272

def bits(X,S):
    return sum(1<<X.index(v) for v in set(S))

def labels(X,Y):
    return tuple(x for i,x in enumerate(X) if (Y>>i)&1)

def subs(Y):
    t=Y
    while True:
        yield t
        if t==0: break
        t=(t-1)&Y

@lru_cache(None)
def edges(X):
    E = [(a,(a+c)//2,c) for a,c in combinations(X,2) if (a+c)%2==0 and (a+c)//2 in X]
    assert sorted(b for _,b,_ in E)==list(X[1:-1])
    assert all(len({v-u for u,v in combinations(H,2)})>=5 for H in combinations(X,4))
    return tuple(bits(X,e) for e in E)

@lru_cache(None)
def covers(X,R):
    base=bits(X, (X[0],) if R&1 else ()) | bits(X, (X[-1],) if R&2 else ())
    active=[e for e in edges(X) if not (base&e)]
    return tuple(s for s in subs(bits(X,X[1:-1])) if all(e&s for e in active))

def cheapest(X,R,S):
    return min(c.bit_count() for c in covers(X,R) if c&S==S)

def optimal(X,R,k):
    cc=covers(X,R)
    assert min(c.bit_count() for c in cc)==k
    return [c for c in cc if c.bit_count()==k]

def small_tables():
    for X,T,k in (
      (O,[(159,98,117,101),(49,83,117,121),(49,75,101,121),
          (49,75,83,119),(49,159,98,119)],4),
      (M,[(136,200,298,528,249,323),(200,528,596,246,272,286),
          (200,528,596,246,272,286),(136,298,528,243,249,400),
          (136,298,528,243,323,400)],6)):
        assert all(len(set(t))==k and bits(X,t) in covers(X,0) for t in T)
        assert all(sum(v in s for s in T)>=2 for v in X[1:-1])
    o=optimal(O,0,4)
    assert len(o)==15
    assert min(sum(bool(c&(1<<i)) for c in o) for i in range(1,len(O)-1))==3
    miss=[p for p in combinations(O[1:-1],2) if not any(c&bits(O,p)==bits(O,p) for c in o)]
    assert set(miss)=={(75,98),(83,101),(98,121),(101,119)}
    assert bits(O,(75,83,98,121)) in covers(O,2)
    assert bits(O,(83,98,117,101)) in covers(O,2)
    assert bits(O,(75,83,117)) in covers(O,3)
    tags=bits(O,(101,119))
    for r in range(4):
        for c in covers(O,r):assert c.bit_count()>=4+(c&tags==tags)-(r==3)
    assert min(c.bit_count() for c in covers(M,3))==4
    m=optimal(M,0,6)
    assert len(m)==22
    assert min(sum(bool(c&(1<<i)) for c in m) for i in range(1,len(M)-1))==6
    miss=[p for p in combinations(M[1:-1],2) if not any(c&bits(M,p)==bits(M,p) for c in m)]
    assert set(miss)=={(136,272),(298,596),(272,298),(243,246),(286,323)}
    print('Five-row distributions, O choices and lower bounds PASS',flush=True)

def modes():
    full=bits(M,M[1:-1])
    doubles=optimal(M,3,4)
    allmodes={}
    for r in [1,2]:
        singles=optimal(M,r,5)
        T={(x|y|z,(x&y)|(x&z)|(y&z)) for x,y in combinations_with_replacement(singles,2) for z in doubles}
        assert any(s==full for s,t in T)
        mask=full
        for s,t in T:
            if s==full:mask &= ~t
        assert mask==bits(M,(A,B) if r==1 else (A,B,C,D))
        allmodes[r]=(mask,T)
        print('Assumed',r,'size five',len(singles),'size four',len(doubles),'restricted positions',labels(M,mask))
    hist=Counter()
    for i in subs(allmodes[1][0]):
        for j in subs(allmodes[2][0]):
            need=i|j
            if any(need&s==need and t&k for k,jj in ((i,1),(j,2)) for s,t in allmodes[jj][1]):
                continue
            d=i.bit_count()+j.bit_count()
            hist[d]+=1
            if d==1:assert need==bits(M,(C,))
            if d==2:assert need==bits(M,(A,B))
            assert not (need&~bits(M,(A,B,C,D)))
    print('No gain, by number of distinct directed requests:',sorted(hist.items()),flush=True)
    assert hist==Counter({0:1,1:1,2:4,3:9,4:9,5:5,6:1})

def second():
    costs={
       (): [6,5,5,4], (C,): [6,5,6,4],
       (A,): [6,5,5,5],(B,):[6,5,5,5],
       (A,C): [6,5,6,5],(B,D):[6,5,5,5]}
    for s,v in costs.items():
        assert [cheapest(M,r,bits(M,s)) for r in range(4)]==v
    for d,(p,q) in enumerate((((),()),((),(C,)),((A,),(B,)),((A,C),(B,D)))):
        assert Q(sum(costs[p])+sum(costs[q]),8)==5+Q(d,8)
    # If two roots from one M owner were the roots of a second M, their
    # midpoint would be a new middle.  Check a forbidden equal sum in each case.
    for x,y in combinations((A,B,C,D),2):
        h=(x+y)//2
        assert x+y==2*h and (h in M or any(h+z==u+v and len({z,u,v,h})==4
                                  for z in M for u,v in combinations(M,2)))
    m=bits(M,M[1:-1])
    avg=Q(sum(cheapest(M,0,s) for s in subs(m)),1<<12)
    assert avg==Q(15745,2048) and avg<8
    print('Simultaneous preselection, six forbidden pairs, average cost',avg,flush=True)

def arithmetic():
    # Excess for a nonordinary M and per exterior terminal request.
    assert Q(3,5)*30==3*6==18
    assert Q(16,3)-Q(21,4)==Q(1,12)
    assert Q(1,12*19)==Q(1,228)
    p=Q(2,3)
    q=Q(3,5)*Q(1,5)+Q(2,5)*Q(2,5)
    assert q==Q(7,25)
    assert Q(6,22)>=p*q
    costs=[(p*q)**2,p*Q(3,5)/15,(1-p)/2*p*q,Q(1,22)]
    assert min(costs)>=Q(1,40)
    assert Q(4,9)-Q(2,5)==Q(2,45)
    assert Q(2,3)+Q(5,200)==Q(83,120)
    assert (Q(159,228)-Q(83,120))/160>Q(1,32000)
    assert Q(1,200*160)==Q(1,32000)
    print('Final common gain',Q(1,32000),'PASS')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    small_tables()
    modes()
    second()
    arithmetic()
