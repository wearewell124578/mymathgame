"""Standalone cross-check for Erdos #757, draft 29. Python >=3.10.
No profile tables or functions are imported from the primary verifier.
"""
from itertools import combinations, product
from functools import lru_cache
from fractions import Fraction
from math import lcm

if not __debug__:raise SystemExit("Use Python without -O.")


def make(k):
    # Rational coordinates, clearing one common denominator at the very end.
    X=[Fraction(i) for i in (0,1536,520,712,336,328,344,488,168,936,640,80008)]
    for i in (0,4,1):X.append((X[i]+X[-1])/2)
    a,b=12,14
    for _ in range(k):
        z=[X[a]+(X[b]-X[a])*r/200 for r in (97,88,106,125,87,53,153,89,121)]
        a,b=len(X),len(X)+1
        X.extend(z)
    X.append(2*X[0]-X[13])
    m=lcm(*(x.denominator for x in X))
    return [int(m*x) for x in X]


def exact(V,check4=True):
    if check4:
        for T in combinations(V,4):
            assert len({abs(a-b) for a,b in combinations(T,2)})>=5
    E=[]
    roots=set(range(len(V)))
    for j in combinations(range(len(V)),3):
        a,b,c=sorted(j,key=V.__getitem__)
        if V[a]+V[c]==2*V[b]:
            E.append(tuple(j))
            roots.remove(b)
    E.sort(key=max,reverse=True)
    incident=[sum(1<<i for i,e in enumerate(E) if v in e) for v in range(len(V))]
    full=(1<<len(E))-1
    @lru_cache(None)
    def cover(M):
        if not M:return 0
        e=E[(M&-M).bit_length()-1]
        return 1+min(cover(M&~incident[x]) for x in e)
    def forced(U):
        M=full
        for v in U:M&=~incident[v]
        return len(U)+cover(M)
    return E,roots,forced


def verify_actual(k):
    A=make(k)
    G=A[:-1]
    E,R,f=exact(G,False)
    t=4*k+5
    assert (len(G),len(E),f(()))==(15+9*k,12+9*k,t)
    assert R=={1,11,0}
    assert {v for v in range(len(G)) if f([v])==t+1}=={0,1,11,13,17,20,21}
    assert all(f([1,11,v])==t+2 for v in (0,13))
    F,S,g=exact(A)
    assert S=={1,11,len(G)} and set(F)==set(E)|{(0,13,len(G))}
    assert g(())==t+1 and all(g([v])==t+1 for v in S)
    assert all(g(pair)==t+2 for pair in combinations(S,2))
    assert sorted(sum(v in e for e in F) for v in S)==[1,1,2]
    print("direct exact check",k,(len(G),len(E),t),(len(A),len(F),g(())))


def allocation():
    # Four removed edges at a degree-four vertex.
    for k in (3,4):
        n=0
        for T in product(list(combinations(range(k),2))+[(j,j) for j in range(k)],repeat=4):
            if any(sum(j in A for A in T)<2 for j in range(k)):continue
            n+=1
            def allowed(choice,s):
                if k==4:return len(set(choice))==4
                for j in range(k):
                    idx=[i for i,v in enumerate(choice) if v==j]
                    if len(idx)>2:return False
                    if len(idx)==2 and j!=s and not any(T[i]==(j,j) for i in idx):return False
                return True
            for s in range(k):
                assert any(allowed(z,s) for z in product(*T))
        print("four-edge assignments",k,n)


def forced_pattern():
    # p,P,q,Q,r,s = 0,...,5. Other labels are normalized in order of use.
    # A leaf edge is represented by its pair of endpoints only.
    good=set()
    for D,E,F,G in product(range(10),repeat=4):
        L=[(0,1),(2,3),(4,5),(2,4,D),(2,5,E),(3,D,E),(0,4,F),(0,5,G),(1,F,G)]
        if any(len(T)!=len(set(T)) for T in L):continue
        S={tuple(sorted(T)) for T in L}
        pairs=[p for T in S for p in combinations(T,2)]
        if len(pairs)!=len(set(pairs)):continue
        if any(sum(x in T for T in S)>3 for x in range(6)):continue
        if (0,2) in pairs or (1,4) in pairs:continue
        if any(tuple(sorted(e)) not in pairs for e in [(1,2),(1,3),(4,2),(4,3)]):continue
        Z={x for T in S for x in T}
        assert len(Z)+3-len(S)<3
        canon={i:i for i in range(6)}
        good.add(tuple(canon.setdefault(x,len(canon)) for x in (D,E,F,G)))
    assert good=={(6,1,3,6)}
    print("forced ten-point pattern",good)


def packing():
    # Maximal tight families on six marked points share at most one point.
    # Look at families containing no more than four of the six points each.
    V=range(6)
    choices=[set(C) for k in (4,3) for C in combinations(V,k)]
    def best(rest):
        return max([0]+[(4 if len(S)==4 else 1)+
                        best([T for T in rest[i+1:] if len(S&T)<=1]) for i,S in enumerate(rest)])
    t=best(choices)
    assert t<10
    print("tight triples with at most four per family",t)


def pure(k):
    n=5*k+3
    E=[(i,i+1,i+3) for i in range(n-3)]
    def dp(forced=()):
        D={0:0}
        for j in range(n):
            B={}
            for r,t in D.items():
                for s in (0,1):
                    if not s and j in forced:continue
                    if j>=3 and not (s or r&6):continue
                    u=(r*2+s)&7
                    B[u]=min(B.get(u,n),t+s)
            D=B
        return min(D.values())
    assert dp()==2*k
    assert {j for j in range(n) if dp([j])==2*k}=={v for v in range(n) if v%5 in (3,4)}
    assert dp([0,n-2,n-1])==dp([5,n-2,n-1])==2*k+2
    print("pure family",n,2*k,n-2*k)


if __name__=="__main__":
    allocation()
    forced_pattern()
    packing()
    for k in (1,2,4,5):verify_actual(k)
    for k in (1,2,5,10,25):pure(k)
    print("CHECKS PASSED")
