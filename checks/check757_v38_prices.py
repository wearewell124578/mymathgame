"""Finite arithmetic checks for the joint-pricing lemma. Python 3.10+, no -O."""
from fractions import Fraction as F
from itertools import combinations,product

if not __debug__:
    raise RuntimeError("Enable assertions")


def pack_example():
    # Three independent arithmetic progressions, in three disjoint coordinates.
    A=[b+j*t for b,t in ((0,1),(25,5),(625,125)) for j in range(3)]
    assert len(set(A))==9
    assert len({a+b for a,b in combinations(A,2)})==36
    assert [(a,(a+b)//2,b) for a,b in combinations(A,2)
            if (a+b)%2==0 and (a+b)//2 in A]==[tuple(A[j:j+3]) for j in range(0,9,3)]
    items=[1,2,3,5,6,9]
    bins=[4,10,12]
    assert sum(items)==sum(bins)
    for assignment in product(range(3),repeat=6):
        assert [sum(a for i,a in zip(assignment,items) if i==j)
                for j in range(3)]!=bins
    twice=[[3,1],[9,1],[9,3],[2,2],[5,5],[6,6]]
    assert [sum(box) for box in twice]==bins*2
    assert sorted(x for box in twice for x in box)==sorted(items*2)
    print("single assignments excluded:",3**len(items),"double assignment verified")


def normalize(raw,q):
    L=len(raw)-1
    costs=[F(0)]
    for t in range(1,L+1):
        costs.append(min(raw[s]+costs[t-s] for s in range(1,t+1)))
    assert all(costs[x+y]<=costs[x]+costs[y] for x in range(L+1)
               for y in range(L+1-x))
    costs[-1]=0
    # In these arrays, horizontal and vertical units are both 1/L.
    def c(a):
        return max(q*a,(q-1)*a)
    f=[min(costs[s]+c(t-s) for s in range(L+1)) for t in range(L+1)]
    assert f[0]==f[L]==0
    for x in range(L+1):
        assert 0<=f[x]<=costs[x]<=raw[x]
        for y in range(x,L+1):
            assert (q-1)*(y-x)<=f[y]-f[x]<=q*(y-x)
        for y in range(L+1-x):
            assert f[x+y]<=f[x]+f[y]
        for y in range(L+1):
            for bit in (0,1):
                assert (bit-q)*(y-x)<=c(x-y)


def test_normalization():
    cases=0
    for q in (F(0),F(1,3),F(4,9),F(1,2),F(1)):
        for L in range(1,6):
            for knobs in product((0,1,2),repeat=L):
                p=[F(0)]+[q*x*k/2 for x,k in enumerate(knobs,1)]
                normalize(p,q)
                cases+=1
    print("normalization cases:",cases)


def half_test():
    tests=0
    for A in ([0,1,2],[0,1,2,5,8],[0,49,75,83,98,101,117,119,121,159,269]):
        n=len(A)
        rows=[]
        for i,j in combinations(range(n),2):
            u=A[i]+A[j]
            if u%2==0 and u//2 in A:
                rows.append((i,j,A.index(u//2)))
        edges=[sum(1<<k for k in e) for e in rows]
        mids={z for x,y,z in rows}
        assert len(mids)==len(rows)
        covers=[C for C in range(1<<n) if all(C&e for e in edges)]
        minimal=[C for C in covers if all(any(C&e==1<<j for e in edges)
                  for j in range(n) if C>>j&1)]
        tau=min(C.bit_count() for C in covers)
        for S in range(1<<n):
            a=sum(S>>j&1 for j in range(n) if j not in mids)
            b=S.bit_count()-a
            tw=min(sum(F(1,2) if S>>j&1 else 1 for j in range(n) if C>>j&1)
                   for C in minimal)
            J=max((C&S).bit_count()-2*(C.bit_count()-tau) for C in minimal)
            Dw=4*(n-F(a+b,2))-9*tw
            assert Dw==4*n-9*tau-2*(a+b)+F(9,2)*J
            if n==3 and a==2 and b==1:
                assert Dw==F(3,2)
            tests+=1
    for r,s in product(range(1,7),repeat=2):
        for a,b in product(range(-5,6),repeat=2):
            assert (F(a,2*r)<F(-b,2*s))==(s*a+r*b<0)
    print("half-price identities:",tests)


if __name__=="__main__":
    pack_example()
    test_normalization()
    half_test()
