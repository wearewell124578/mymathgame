"""Alternative finite checks for draft 27. No imports from the main checker."""
from itertools import combinations, product

if not __debug__:
    raise SystemExit("Run without -O.")


def direct():
    # Closed form in Z[sqrt(5)] after doubling the expression.
    # z_t = 24 - 12*(rho^t+sigma^t) - 5*sqrt(5)*(rho^t-sigma^t).
    def element(i):
        a,b = 1,0
        for j in range(i):
            a,b = b,a-b
        return 24-12*(2*a-b)-25*b
    z = [element(i) for i in range(53)]
    assert z[:9]==[0,11,13,22,15,31,8,47,-15]
    assert len(set(z)) == 53
    # Directly test all 4-sets by positive differences.
    assert all(len({abs(a-b) for a,b in combinations(U,2)}) >= 5 for U in combinations(z,4))
    edges=set()
    for i,j,k in combinations(range(53),3):
        for v in (i,j,k):
            if 3*z[v]==z[i]+z[j]+z[k]:
                edges.add((i,j,k,v))
    assert edges == {(i,i+1,i+3,i+1) for i in range(50)} | {(0,4,8,0)}
    print("53-entry closed form and all 292825 four-sets checked")


def determinants():
    heart=[]
    for k in range(1,4):
        def det(R):
            if len(R)==1:
                return R[0][0]
            return sum((-1)**j*x*det([v[:j]+v[j+1:] for v in R[1:]])
                       for j,x in enumerate(R[0]))
        best=0
        for U in combinations(list(product((0,1), repeat=k)), k+1):
            R=[[a-b for a,b in zip(v,U[0])] for v in U[1:]]
            d=abs(det(R))
            best=max(best,d)
            if d>1:
                assert k==3 and d==2
                assert len({sum(u)%2 for u in U})==1
                heart.append(U)
        assert best==[1,1,2][k-1]
    assert len(heart)==2
    print("determinants 1,1,2; two parity tetrahedra")


def cyclic():
    # Direct cyclic covers. No finite-state boundary transitions are used.
    for b in range(1,6):
        n = 4*b
        hit = [(1<<j) | (1<<((j-1)%n)) | (1<<((j-3)%n)) for j in range(n)]
        def cover(T):
            r=0
            for x in T:
                r |= hit[x]
            return r == (1<<n)-1
        t=next(a for a in range((n+2)//3,n+1) if any(cover(T) for T in combinations(range(n),a)))
        assert 9*t-4*n==[2,4,-3,-1,-8][b-1]
    print("direct cyclic covers at 4,8,12,16,20 anchors confirmed")


def two_slots():
    # A layout where all rows are triples and all anchor slots are used.
    L=64
    s=L+1
    k=2*s*s+1
    colors=list(range(k))+[-1]*k
    for i in range(k):
        colors[k+s*i%k]=i
    assert min(colors)>=0
    visited=set()
    for i,a in enumerate(colors):
        for b in colors[i+1:i+1+L]:
            assert a != b
            key=min(a,b)*k+max(a,b)
            assert key not in visited
            visited.add(key)
    assert len(visited)==L*(2*k)-L*(L+1)//2
    print("all slots used:", k, "triples,", 3*k, "points,", len(visited), "distinct close pairs")


def host():
    # Calculate the independence number by splitting vertices into a subset
    # of the first 11 and the two other 11-point blocks with two overlaps.
    O = [0,49,75,83,98,101,117,119,121,159,269]
    U = {x*269**2 for x in O}
    V = {101*269**2+18*269*x for x in O}
    W = {101*269**2+101*18*269+18**2*x for x in O}
    S = sorted(U|V|W)
    assert len(S)==29 and not U & W
    d = [b-a for a,b in combinations(S,2)]
    # Check differences by counting occurrences and the progression edges below.
    assert len(d)-len(set(d))==27
    E = [set(e) for e in combinations(S,3) if 2*e[1]==e[0]+e[2]]
    assert len(E)==27 and all(len(A&B)<=1 for A,B in combinations(E,2))
    assert all(any(e<=a for a in (U,V,W)) for e in E)
    prev={frozenset():0}
    for left,X,right in [(set(),U,V),(U,V,W),(V,W,set())]:
        new={}
        for size in range(12):
            for r in combinations(X,size):
                r=frozenset(r)
                if any(e<=r for e in E):
                    continue
                p,q=r&left,r&right
                if p in prev:
                    new[q]=max(new.get(q,-1),prev[p]+size-len(p))
        prev=new
    assert prev=={frozenset():17}
    print("host alpha=17 by two-point interfaces")


if __name__ == '__main__':
    direct()
    determinants()
    cyclic()
    two_slots()
    host()
    print('DRAFT 27 ALTERNATE CHECKS PASSED')
