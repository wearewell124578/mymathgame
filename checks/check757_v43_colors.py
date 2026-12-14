"""Erdos 757 v43. Three covers per block, including all leafless tight 8-sets.
Only the Python standard library is needed. Run without -O.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations as choose, combinations_with_replacement as multichoose
from itertools import product
from math import gcd, lcm

O = (0,49,75,83,98,101,117,119,121,159,269)
M = (0,136,200,243,246,249,272,286,298,323,400,528,596,1056)
K = (0,4,7,8,9,14)
B = (0,9,11,13,18,25,26,41)


def triples(X):
    assert len(set(X)) == len(X)
    assert all(len({abs(x-y) for x,y in choose(A,2)}) >= 5 for A in choose(X,4))
    E = [(a,(a+b)//2,b) for a,b in choose(X,2) if (a+b)%2==0 and (a+b)//2 in X]
    assert sorted(x[1] for x in E) == list(sorted(X)[1:-1])
    return tuple(map(frozenset,E))


def hits(J,E):
    return all(not J.isdisjoint(e) for e in E)


def colors(P,x):
    return {j for j,c in enumerate(P) if x in c}


def diffprob(P,x,y):
    A,B = colors(P,x),colors(P,y)
    return Q(sum(i!=j for i in A for j in B),len(A)*len(B))


def standard_tables():
    # A missing M root, when assumed, is paid for separately in the proof.
    om = (
        ((49,119,121,159),(98,101,117,159),(49,75,83,117)),
        ((49,119,121,159),(49,75,101,121),(49,83,98,117)),
    )
    m1 = (
        ((243,298,323,528,596),(136,246,249,286,528),(200,249,272,400,1056)),
        ((200,246,323,528,596),(136,243,249,272,400),(249,286,298,400,1056)),
        ((243,298,323,528,596),(136,200,246,323,528),(249,272,286,400,1056)),
    )
    m2 = (
        ((249,272,286,400,596),(136,243,298,323,400),(0,200,246,323,528)),
        ((200,249,272,323,596),(136,246,286,298,400),(0,243,246,249,528)),
        ((200,249,272,400,596),(136,243,298,323,400),(0,246,286,298,528)),
    )
    for X,r,active,tab in ((O,None,None,om),(M,0,1056,m1),(M,1056,0,m2)):
        E = triples(X)
        V = set(X[1:-1]) if X==O else set(X)-{r}
        for P in tab:
            assert set().union(*map(set,P))==V
            assert all(len(set(c))==(4 if X==O else 5) for c in P)
            assert all(hits(set(c)|{r},E) for c in P)
            if X==M: assert colors(P,active)=={2}
        for x,y in choose(V,2):
            p = sum(diffprob(P,x,y) for P in tab)/len(tab)
            if tab==m2:
                if {x,y}=={0,528}: assert p==0
                elif 0 in (x,y): assert p>=Q(1,10)
            else: assert p>=Q(1,10)
        if tab==m1: assert sum(len(colors(P,528))==2 for P in tab)==2
    print('O and M row sizes, coverage, separations, and C multiplicity PASS')


def orientations(E):
    """Enumerate midpoint choices on a given 6-edge, 8-vertex incidence system.
    Set the two unused vertices at 0 and 1. Keep exact solutions only.
    """
    result=set()
    for mids in product(*E):
        if len(set(mids))!=6: continue
        roots=sorted(set(range(8))-set(mids))
        A=[]
        for e,v in zip(E,mids):
            # 2*x_v - x_a - x_b = 0, root 1 is moved to RHS
            row=[2 if j==v else -int(j in e) for j in mids]+[int(roots[1] in e)]
            A.append(list(map(Q,row)))
        for j in range(6):
            t=next((u for u in range(j,6) if A[u][j]),None)
            if t is None: break
            A[j],A[t]=A[t],A[j]
            A[j]=[z/A[j][j] for z in A[j]]
            for u in range(6):
                if u!=j and A[u][j]:
                    A[u]=[x-A[u][j]*y for x,y in zip(A[u],A[j])]
        else:
            X=[Q(0)]*8
            X[roots[1]]=Q(1)
            for v,row in zip(mids,A): X[v]=row[-1]
            assert all(2*X[v]==sum(X[i] for i in e if i!=v) for v,e in zip(mids,E))
            if len(set(X))<8 or min(X)<0 or max(X)>1: continue
            if not all(len({abs(x-y) for x,y in choose(A,2)})>=5 for A in choose(X,4)): continue
            result.add(min(tuple(sorted(X)),tuple(sorted(1-x for x in X))))
    return result


def leafless():
    # The two degree-3 vertices are 0 and 1.
    cycle=((0,2,3),(0,4,5),(0,6,7),(1,3,4),(1,5,6),(1,7,2))
    path=((0,1,2),(0,3,4),(1,4,5),(0,5,6),(1,6,7),(2,3,7))
    assert not orientations(cycle)
    X=orientations(path)
    assert len(X)==37
    many_chains(X)
    assert tuple(Q(x,B[-1]) for x in B) in X
    E=tuple(map(frozenset,path))
    V=set(range(8))
    assert not any(hits(set(c),E) for c in choose(V,2))
    C=[set(c) for c in choose(V,3) if hits(set(c),E)]
    H=[P for P in multichoose(C,3) if set.union(*P)==V]
    assert (len(C),len(H))==(8,5)
    count=Counter(v for P in H for v in V if len(colors(P,v))==2)
    assert sorted(count.values())==[1]*5
    assert V-set(count) in E
    p=min(sum(diffprob(P,x,y) for P in H)/len(H) for x,y in choose(V,2))
    assert p>=Q(1,10)
    print('Leafless 8-sets: two incidence patterns yield 0 and 37 affine classes')
    print('Three-row choices',len(H),'unrepeatable edge',sorted(V-set(count)),
          'minimum separation',p)


def many_chains(classes):
    dist=Counter()
    maximum=0
    for Z in classes:
        assert Z!=tuple(1-x for x in reversed(Z))
        d=lcm(*(x.denominator for x in Z))
        maximum=max(maximum,d)
        X=tuple(int(x*d) for x in Z)
        E=triples(X)
        H=[set(J) for J in choose(X,3) if hits(set(J),E)]
        assert len(H)==8
        pairs=[(a,b) for a,b in choose(X[1:-1],2) if not any({a,b}<=J for J in H)]
        assert all(gcd(b-a,269)==1 for a,b in pairs)
        if X==B: assert (13,26) in pairs
        dist[len(pairs)]+=1
    assert maximum==62 and dist=={4:13,5:9,6:12,7:2,8:1}
    assert sum(k*v for k,v in dist.items())==191
    E=triples(O)
    assert gcd(18,269)==1
    assert all((a+b)!=269 for a,b in product(O[1:-1], repeat=2))
    assert hits({49,75,83,117},E)
    for k in range(12):
        for J in choose(O,k):
            QJ=set(J)
            if hits(QJ,E):
                assert len(QJ-{0,269})>=4+({101,119}<=QJ)-({0,269}<=QJ)
    assert 191*2**7==24448
    assert all((80*(9*k+8)+55+146)//147==5*k+5 for k in range(8))
    # Integer instance with outer B and k=7 non-reflected O blocks.
    Y=set(B)
    a,b=13,26
    for i in range(7):
        block=[269*a+(b-a)*x for x in O]
        Y={269*x for x in Y}|set(block)
        a,b=[269*a+(b-a)*x for x in (101,119)]
    Y=sorted(Y)
    assert len(Y)==71
    assert len({a+b for a,b in choose(Y,2)})==71*70//2
    E=[{a,(a+b)//2,b} for a,b in choose(Y,2) if (a+b)%2==0 and (a+b)//2 in Y]
    assert len(E)==69 and all(len(u&v)<=1 for u,v in choose(E,2))
    print('Chain extensions',dict(sorted(dist.items())),'width',maximum,
          'affine classes at n=71 at least 24448, integer instance PASS')


def numbers():
    E=triples(K)
    P=({0,9},{4,7},{8,14})
    assert set.union(*P)==set(K) and all(hits(c,E) for c in P)
    assert 4*(len(K)-2)+3-3*sum(map(len,P))==1
    # Counts used for the two opposite sweep orders.
    assert Q(1,10)**2*Q(1,4)*Q(1,3)==Q(1,1200)
    assert Q(1,5)*Q(2,3)*Q(1,2)*Q(1,3)==Q(1,45)
    assert Q(1,5)*Q(1,3)>=Q(1,45)
    assert Q(2,3)*Q(1,3)>=Q(1,45)
    assert 12+2400+3+45+5*(6+Q(9,2))<=3000
    assert Q(4,9)-Q(2,5)==Q(2,45)
    assert Q(3,5)-Q(2,45)==Q(5,9)
    print('Strict 6-set, gains, and coefficients PASS')


if __name__=='__main__':
    assert __debug__
    standard_tables()
    leafless()
    numbers()
