"""Exact check for Section 3.1 of Draft 42. Use the Draft 41 atom tables."""
from itertools import product, combinations
from collections import Counter
from check757_v41_21 import (deg,label,joined,atoms,U,L,compatible,covers,near)
if not __debug__:
    raise RuntimeError("Enable assertions")
def exact():
    yield [(0,1,2)]
    for name,e in atoms.items():
        if name!='X':yield label(e)
    for a,b in product([U,L],repeat=2):
        for e in joined(a,b):yield label(e)
def marks(E):
    D=deg(E); NB={v:set().union(*(set(e) for e in E if v in e))-{v} for v in D}
    R=[]
    for x in D:
        if D[x]!=2:continue
        A,B=[set(e)-{x} for e in E if x in e]
        if all(i not in NB[j] and NB[i]&NB[j]=={x} for i,j in product(A,B)):
            R.append(x)
    return R
def bad(E):
    n=len(deg(E));t={3:1,10:4,17:7}[n]
    D=deg(E);C=compatible(covers(E,t),n)
    X=[i for i in D if D[i]<3]
    P=[((i,j),C[i]|C[j]) for i,j in combinations(X,2) if not near(E,i,j)]
    a,b=n,n+1
    for (p,c),(q,d) in combinations(P,2):
        if any(D[y]>=2 for y in set(p)&set(q)):continue
        h=c&d
        for x in X:
            if x in p+q or h&C[x]:continue
            if not set(p)&set(q):yield 1,E+[(a,b,x),(a,)+p,(a,)+q]
            for u,v in ((p,q),(q,p)):
                yield 2,E+[(a,b,x),(a,)+u,(b,)+v]
        if set(p)&set(q):continue
        for r,f in P:
            if h&f or set(r)&set(p+q):continue
            yield 3,E+[(a,)+p,(a,)+q,(b,)+r]
def test():
    D={}
    for i,E in enumerate(exact()):
        C=Counter()
        for t,F in bad(E):
            assert max(deg(F).values())<=3 and len(F)==len(E)+3
            assert not marks(F)
            C[t]+=1
        D[i]=tuple(C[j] for j in range(1,4))
    assert len(D)==24 and D[0]==(0,0,0)
    assert [D[i] for i in range(1,5)]==[(22,52,0),(33,66,0),(48,96,0),(34,78,0)]
    assert all(D[i]==(4,8,0) for i in range(5,24))
    print("PASS 24 exact residual graphs",tuple(map(sum, zip(*D.values()))))
if __name__=='__main__':test()
