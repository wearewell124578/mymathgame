"""Bottom-up verification of the finite arithmetic in draft 20.
No use of the recursive checker. All divisions in comparisons are exact.
"""
from itertools import combinations, product
from fractions import Fraction as Q

def build():
    # A state is (n, m, tau). Use bottom-up multiset convolution for the
    # one-, two-, and three-component residuals. Keep the number of one-edge
    # components to account for their joint restriction.
    known={}
    mult=[{}, {}, {}, {}]
    for n in range(3,90):
        for m in range(1,n-1):
            t,w=divmod(6*n+5*m+1,24)
            if w>2 or not (0<t<=m and 13*t<=3*n+3*m+1 and 15*t<=3*n+4*m+2):continue
            key=(n,m,t)
            if m==1:
                assert key==(3,1,1)
                known[key]=1
            else:
                upper=[1 if w<2 else (3*(n-m))//4]
                for j,i,c in [(4,0,1),(4,0,2),(4,0,3),(3,1,2)]:
                    for h in range(c+1):
                        a=mult[c].get((n-1-i,m-j,t-1,h))
                        if a is not None:upper.append(a+i-(max(0,h-1) if c==3 else 0))
                known[key]=max(upper)
            one=(n,m,t,int(m==1))
            mult[1][one]=known[key]
            for c in (2,3):
                for u,b in mult[c-1].items():
                    if n+u[0]>89:continue
                    new=tuple(x+y for x,y in zip(one,u))
                    mult[c][new]=max(mult[c].get(new,0),known[key]+b)
    assert [known[x] for x in [(32,29,14),(34,31,15),(41,37,18),(89,85,40)]]==[5,2,3,5]
    assert {h:t for (n,m,z,h),t in mult[2].items() if (n,m,z)==(30,26,13)}=={1:2}
    print('connected states',len(known))
    return known

def bounds(L):
    # Different indexing: first total order, number of private points and
    # transversal size, then permitted number of original triples.
    # The continuous estimate proves all three checks outside k<=312.
    for num,den,rate in [(22,23,Q(1,11)),(31,32,Q(4,35))]:
        assert Q(163*num,den)-148+Q(27,311)<88*rate
    assert 489*313>8*(45*313+705)
    failures=[set() for _ in range(3)]
    for n in range(22,470):
        for b in range(n//3+2):
            k=n-b
            if not(16<=k<=312 and 2*b<=k+1):continue
            for t in range((4*n-7+8)//9,(11*n-9)//24+1):
                D=4*n-9*t
                for cut,pen in [(2,0),(3,0),(6,10),(8,13)]:
                    req=cut-D
                    if req<=0:continue
                    for index,(ratio,sub,cost) in enumerate([(Q(7,8),0,Q(0)),(Q(22,23),2,Q(1,11)),(Q(31,32),2,Q(4,35))]):
                        if req<=cost*(k-2):continue
                        mmax=int(ratio*(k-sub)-(Q(1,8) if index==0 else Q(0)))
                        mmin=max(1,(24*t+pen-1-6*n+4)//5-b,8*t-4*k-1)
                        if mmax<mmin:continue
                        for m in range(mmin,mmax+1):
                            w=6*n+5*(m+b)+1-24*t
                            failures[index].add((k,b,m,cut,D,w))
                            if cut==3:assert L[n,m+b,t]<b
                            else:
                                assert cut==8 and w in (13,15)
                                assert L[n+1,m+b+1,t+1]<b-1
                                assert w==13 or (n,m+b,t)==(31,28,13)
    assert [len(s) for s in failures]==[10,1,1]
    print('finite exceptions',list(map(len,failures)))

def small():
    # Test the exact cut formula for every pair of small linear triple systems
    # on five points per side with two shared vertices, including isolated ones.
    P={0,1}
    def models(V):
        tr=list(map(frozenset,combinations(sorted(V),3)))
        for r in range(3):
            for H in combinations(tr,r):
                if any(len(a&b)>1 for a,b in combinations(H,2)):continue
                yield H
    def tau(V,H):
        return next(i for i in range(len(V)+1) if any(all(not e.isdisjoint(U) for e in H)
                    for U in combinations(sorted(V),i)))
    def response(V,H):
        return [tau(V-Q,[e for e in H if not e&Q]) for Q in [set(),{0},{1},P]]
    A=set(range(5))
    B=P|{5,6,7}
    total=0
    for X,Y in product(models(A),models(B)):
        if any(len(a&b)>1 for a in X for b in Y):continue
        a,b=response(A,X),response(B,Y)
        assert tau(A|B,X+Y)==min(u+v+s for u,v,s in zip(a,b,(0,1,1,2)))
        total+=1
    print('small cut tests',total)

def prisms():
    for s in range(5,26):
        # Solve the two cyclic midpoint recurrences with free rung values.
        b=2**(s+4)
        den=2**s-1
        R=[den*b**i for i in range(s)]
        T=[sum(2**(s-1-h)*b**((i-h)%s) for h in range(s)) for i in range(s)]
        U=[sum(2**(s-1-h)*b**((i+1+h)%s) for h in range(s)) for i in range(s)]
        assert all(2*T[i]==T[i-1]+R[i] and 2*U[i-1]==U[i]+R[i] for i in range(s))
        A=set(T+U+R)
        assert len(A)==3*s
        sums=[a+b for a,b in combinations(A,2)]
        assert len(set(sums))==len(sums)
        assert {x for x in A if 2*x in sums}==set(T+U)
    print('prisms 5..25')

if __name__=='__main__':
    bounds(build())
    small()
    prisms()
    print('v20 independent PASS')
