"""Erdos 757, draft 29. Python >=3.10. Standard library, exact arithmetic.
Use: python check757_v29.py
Use: python check757_v29.py --points 4  to print the two integer sets.
"""
from itertools import combinations, combinations_with_replacement, product
from math import gcd
from collections import Counter
import sys

if not __debug__:
    raise SystemExit("Use Python without -O.")

BASE=(0,1536,520,712,336,328,344,488,168,936,640,80008,40004,20170,10853)
EXTRA=-20170
B=(0,200,97,88,106,125,87,53,153,89,121)
W=(1,11,0,13)

def graph(A):
    # A record has its midpoint first.
    D={2*x:i for i,x in enumerate(A)}
    assert len(D)==len(A)
    pairs=set()
    incidence=set()
    E=set()
    for a,b in combinations(range(len(A)),2):
        s=A[a]+A[b]
        assert s not in pairs
        pairs.add(s)
        if s in D:
            r=D[s]
            E.add((r,a,b))
            for e in combinations(sorted((r,a,b)),2):
                assert e not in incidence
                incidence.add(e)
    assert len({e[0] for e in E})==len(E)
    return E

def roots(A,E):
    return set(range(len(A)))-{x for x,i,j in E}

def checksum():
    H=graph(B)
    assert len(H)==9 and roots(B,H)=={0,1}
    assert all(not {0,1}.issubset(e) for e in H)
    P=list(combinations_with_replacement(B[2:],2))
    assert all((x+y)%200 for x,y in P)
    assert [(x,y,z) for x,y in P for z in B[2:] if (x+y-z)%200==0]==[
        (53,53,106),(153,153,106)]
    assert gcd(200,9)==gcd(200,BASE[12]-BASE[14])==1
    E=graph(BASE)
    assert len(E)==12 and roots(BASE,E)=={0,1,11}
    assert graph(BASE+(EXTRA,))==E|{(0,13,15)}
    return E,H

def masks(E):
    return [sum(1<<i for i in e) for e in E]

def profile(n,E,marks,discount=()):
    edges=masks(E)
    cut=sum(1<<i for i in discount)
    D=[n+1]*(1<<len(marks))
    for C in range(1<<n):
        if not all(C&e for e in edges):continue
        t=sum(((C>>x)&1)<<i for i,x in enumerate(marks))
        D[t]=min(D[t],C.bit_count()-int(bool(cut) and C&cut==cut))
    return D

def chain(k):
    E,F=checksum()
    a=list(BASE)
    u,v=12,14
    scale=1
    for _ in range(k):
        x,y=a[u],a[v]
        assert gcd(200,x-y)==1
        old=len(a)
        ids=[u,v]+list(range(old,old+9))
        a=[200*z for z in a]+[200*x+(y-x)*r for r in B[2:]]
        E.update((ids[t],*sorted([ids[j],ids[l]])) for t,j,l in F)
        u,v=old,old+1
        scale*=200
    assert graph(a)==E and roots(a,E)=={0,1,11}
    b=a+[scale*EXTRA]
    assert graph(b)==E|{(0,13,len(a))}
    return a,b

def check_chain():
    E,F=checksum()
    d=profile(11,F,(0,1,2,3))
    assert d==[4,5,5,6,4,5,5,5,4,5,5,5,5,6,6,6]
    for z,dz in enumerate(d):
        assert dz>=4+int(bool(z&3))+int(z>>2==3)
    G=profile(15,E,W,(12,14))
    H=profile(16,graph(BASE+(EXTRA,)),(1,11,15),(12,14))
    print("G exact states",G)
    print("H exact states",H)
    assert G==[5,6,6,6,6,6,7,7,6,7,6,7,6,6,7,7]
    assert H==[6,6,6,7,6,7,7,7]
    for k in [1,2,4,5,14,32]:
        a,b=chain(k)
        assert len(a)==15+9*k and len(b)==16+9*k
    print("integer families K=1,2,4,5,14,32 OK")

def optimal_support_and_colors():
    E,F=checksum()
    def support(n,edges,valid):
        D=masks(edges)
        out=set()
        for c in range(1<<n):
            if valid(c) and all(c&e for e in D):
                out.update(i for i in range(n) if c>>i&1)
        return out
    D=masks(E)
    S=[c for c in range(1<<15) if c.bit_count()-int(c>>12&1 and c>>14&1)==5
       and all(c&e for e in D)]
    assert len(S)==15 and all(c>>12&1 and c>>14&1 for c in S)
    assert {i for i in range(15) if not any(c>>i&1 for c in S)}==set(W)
    for i in (1,2,3):
        Z=set(range(2,11))
        delta=int(bool(i))
        valid=lambda c:(c&3)==i and c.bit_count()==4+delta+int((c>>2)&3==3)
        V=support(11,F,valid)
        V0=support(11,F,lambda c:valid(c) and (c>>2)&3 in (1,2))
        Z0=set() if i!=3 else {4,7,8}
        assert Z-V==Z0
        if i==3:assert Z-V0==Z0
        else:
            V1=support(11,F,lambda c:valid(c) and (c>>2)&3!=3)
            assert Z-V1==Z0
    print("seven unavailable vertices verified")
    def colors(L,edges):
        A=[set(s) for s in L.split()]
        assert all(len(z)==4 and z<=set("123456789") for z in A)
        assert all(len(A[i]|A[j]|A[k])==9 for i,j,k in edges)
        return A
    A=colors("2345 6789 2345 1678 1234 1569 1278 2345 6789 3459 6789 1278 1569 1678 2345 1239",
             graph(BASE+(EXTRA,)))
    T=colors("1456 1789 1459 3789 2356 2478 1249 3789 2346 1567 5689",F)
    assert len(A[12]&A[14])==len(T[0]&T[1])==len(T[2]&T[3])==1
    assert not A[0]&A[13]
    print("nine covers, disagreement 8/9")

def power(n):
    # rho**i = a+b*rho, rho**2=1-rho. Integer coding is injective on pair sums.
    X=[(1,0)]
    for _ in range(n-1):
        a,b=X[-1]
        X.append((b,a-b))
    T=1+4*max(abs(a) for a,b in X)
    A=[a+T*b for a,b in X]
    assert graph(A)=={(i+1,i,i+3) for i in range(n-3)}
    return A

def automaton():
    S=list(product(range(2),repeat=3))
    D={v:(0,1) for v in S}
    out=[]
    for m in range(16):
        t=min(sum(v)+D[v][0] for v in S)
        ways=sum(D[v][1] for v in S if sum(v)+D[v][0]==t)
        if m%5==0:assert t==2*(m//5) and ways==1
        if m%5==2:assert t==2*(m//5)+1
        if m%5==3:assert t==2*(m//5)+2
        out.append((tuple(D[v][0] for v in S),tuple(D[v][1] for v in S)))
        if m in [0,5,10,15]:print("DP",m,*(''.join(map(str,r)) for r in out[-1]))
        N={}
        for a,b,c in S:
            opts=[(d+D[b,c,d][0],D[b,c,d][1]) for d in range(2) if a+b+d]
            f=min(z[0] for z in opts)
            N[a,b,c]=f,min(2,sum(k for v,k in opts if v==f))
        D=N
    assert out[10][1]==out[15][1] and all(a+2==b for a,b in zip(out[10][0],out[15][0]))
    assert {3,4,8,9}=={i for i in range(10) if i%5 in (3,4)}
    assert all(any(x%5 in (3,4) for x in (i,i+1,i+3)) for i in range(5))
    for n in [8,13,53,103,253]:
        A=power(n)
        assert graph(A+[2*A[0]-A[5]])==graph(A)|{(0,5,n)}

def parameters():
    possible=[]
    for n in range(3,62):
        for t in range(n+1):
            D=4*n-9*t
            if D not in (0,1,4,5):continue
            for d in range(3,n+1):
                P=13*n+9*(n-d)-48*t
                assert 3*P==2*n+16*D-27*d
                if P>=(9 if D<2 else 31):possible.append((n,n-d,t,D,P))
    assert possible==[(52,49,23,1,13),(53,50,23,5,35),(54,51,24,0,9),
                       (55,52,24,4,31),(61,58,27,1,19),(61,57,27,1,10)]
    print("preliminary ranges",possible)

def orientation_check():
    # F7. A unit-coordinate row parallelism or an equal sum is forced in all cases.
    from fractions import Fraction
    E=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(2,4,6)]
    c=Counter()
    for m in product(*E):
        A=[[Fraction(2*(j==v)-(j!=v and j in e)) for j in range(7)] for e,v in zip(E,m)]
        basis={}
        def reduce(x):
            for j,y in basis.items():
                if x[j]:x=[u-x[j]*v for u,v in zip(x,y)]
            return x
        for row in A:
            z=reduce(row)
            if any(z):
                i=next(j for j,q in enumerate(z) if q)
                basis[i]=[v/z[i] for v in z]
        Y=[tuple(reduce([int(i==j) for j in range(7)])) for i in range(7)]
        if len(set(Y))<7:c["equal"]+=1
        else:
            assert len({tuple(a+b for a,b in zip(v,w)) for v,w in combinations(Y,2)})<21
            c["sum"]+=1
    assert c=={"equal":204,"sum":39}
    print("F7",dict(c))

if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--points":
        K=int(sys.argv[2])
        assert K>=1
        for label,A in zip(("G","H"),chain(K)):print(label,*A)
    else:
        orientation_check()
        parameters()
        check_chain()
        optimal_support_and_colors()
        automaton()
        print("CHECKS PASSED")
