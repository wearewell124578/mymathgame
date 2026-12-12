"""Erdos 757, v19. Python 3.10+, use without -O.
Audits the small exceptional shape and the arithmetic of the real examples.
"""
from itertools import combinations as C, product, combinations_with_replacement
from collections import Counter
from math import gcd
import check757_gluing as g
from finite757_v15 import BASE
if not __debug__:raise RuntimeError('Run without -O')
special=((0,1,10),(1,5,9),(2,5,7),(2,6,8),(3,5,8),
         (3,7,9),(4,6,7),(4,8,9),(6,9,10))
core=tuple(tuple(v-1 for v in e) for e in special[1:])

def shape():
    seed=list(g.cores())
    assert Counter(map(len,seed))=={7:5,8:73}
    bad={r for H in seed for r in g.three_forced(H)}
    assert bad=={g.canon(special,11)}
    # The degrees are measured before removing 0; some drop in the core.
    deg=Counter(sum(special,()))
    assert deg[0]==1 and min(deg[v] for v in range(1,11))==2
    assert len(set(sum(core,())))==10 and len(core)==8
    assert not list(g.realize(core,10))
    print('11 vertices: unique abstract obstruction, 10-core excluded')

def examples():
    # A weak pair-sum condition plus linearity implies the four-point test.
    A=BASE
    assert gcd(18,269)==1 and (A[5],A[7])==(101,119)
    R=[]
    for s in (1,2,3,4):
        for a in C(A[1:-1],s):
            for b in product((-2,-1,1,2),repeat=s):
                if b[0]<0 or sum(max(x,0) for x in b)>2 or sum(max(-x,0) for x in b)>2:continue
                t=sum(x*y for x,y in zip(a,b))
                if t%269==0:R.append((a,b,t))
    assert [r for r in R if len(r[0])!=3]==[((49,98),(2,-1),0),((49,159),(1,-2),-269)]
    triples=[r for r in R if len(r[0])==3]
    assert len(triples)==7 and all(b==(1,-2,1) and t==0 for a,b,t in triples)
    E=[e for e in C(range(11),3) if A[e[0]]+A[e[2]]==2*A[e[1]]]
    assert len(E)==9 and all(len(set(a)&set(b))<2 for a,b in C(E,2))
    assert len({x+y for x,y in C(A,2)})==55
    cost=[[99]*4 for _ in range(4)]
    for n in range(12):
        for S in map(set,C(range(11),n)):
            if any(S.isdisjoint(e) for e in E):continue
            f=int(0 in S)+2*int(10 in S)
            h=int(5 in S)+2*int(7 in S)
            cost[f][h]=min(cost[f][h],n)
    assert all(cost[i][j]==4+int(i!=0)+int(j==3) for i,j in product(range(4),repeat=2))
    print('chain',len(R),'residue types',cost)
    M=(0,136,200,243,246,249,272,286,298,323,400,528,596,1056)
    assert all(len({b-a,c-a,d-a,c-b,d-b,d-c})>=5 for a,b,c,d in C(M,4))
    def sidon(S):return len({x+y for x,y in combinations_with_replacement(S,2)})==len(S)*(len(S)+1)//2
    assert sum(map(sidon,C(M,8)))==143 and not any(map(sidon,C(M,9)))
    print('14-vertex additive constant PASS')
    for i in range(1,25):
        assert 4*i-9*((11*i-9)//24)>=2
    for n in range(3,28):
        for d in range(2,n):
            for t in range(1,(11*n-5*d+1)//24+1):
                p=6*n-3*d+1-13*t
                z=7*n-4*d+2-15*t
                if 3*n+n-d<9*t:assert (n,d,t) in ((25,2,11),(27,2,12))
                if 5*p<2*z:assert (n,d,t)==(27,2,12)
    print('parameter arithmetic PASS')

if __name__=='__main__':
    examples()
    shape()
    print('v19 PASS')
