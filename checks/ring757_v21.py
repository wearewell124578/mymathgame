"""Erdos #757, draft 21. Standalone construction and local proofs.
Python 3.10+. Run without -O. Example: python ring757_v21.py 0231 1
Labels in the certificate use zero-based indices in the listed vertex order.
"""
from collections import Counter
from itertools import combinations as C, combinations_with_replacement, product
from fractions import Fraction as Q
import sys
if not __debug__:
    raise SystemExit("Please enable assertions.")

H0=((0, 4, 5), (1, 4, 6), (2, 3, 7), (2, 5, 9), (3, 6, 8), (4, 8, 10), (5, 7, 10), (6, 9, 10), (7, 8, 9))
H1=((0, 4, 5), (1, 4, 6), (2, 3, 7), (2, 5, 8), (3, 9, 10), (4, 8, 9), (5, 7, 10), (6, 7, 9), (6, 8, 10))
E=(H0,H1)
T=((143, 0, 226, 166, 124, 162, 62, 106, 114, 98, 134),
   (0, 143, 166, 226, 82, 164, 204, 196, 182, 168, 132),
   (119, 0, 208, 178, 76, 162, 152, 148, 116, 156, 134),
   (0, 119, 178, 208, 76, 152, 162, 148, 126, 176, 144))

# Letters 0,1 use H0. Letters 2,3 use H1. The low bit labels the input at R.
# The cap uses labels 0,1,2,3 for global coordinates 0,1,L_s,R_s.
ORDERS=((0,2,3,1),(0,3,2,1))
CAPS=[tuple((x,4+i,4+(i+1)%4) for i,x in enumerate(order)) for order in ORDERS]

def formula(t):
    return 4+int(bool(t&3))+int((t&12)==12)

def profile(n,F):
    masks=[sum(1<<x for x in e) for e in F]
    a=[n+1]*16
    for S in range(1<<n):
        if all(S&m for m in masks):
            a[S&15]=min(a[S&15],S.bit_count())
    return a

def check_profile():
    a=[formula(z) for z in range(16)]
    for F in E:assert profile(11,F)==a
    for cap in CAPS:
        b=profile(8,cap)
        assert min(x+y-z.bit_count() for z,(x,y) in enumerate(zip(a,b)))==6
        win={z for z in range(16) if a[z]+b[z]-z.bit_count()==6}
        print('cap states', [format(z,'04b')[::-1] for z in sorted(win)])
        assert {x&3 for x in win}=={x>>2 for x in win}==set(range(4))
        # Test every possible relative order of outer labels, also for s=1.
        for F in E:
            for i,j in product(range(2),repeat=2):
                p=(i,1-i,2+j,3-j)+tuple(range(4,11))
                L=[tuple(p[x] for x in e) for e in F]
                for k in range(9):
                    v=profile(11,L[:k]+L[k+1:])
                    assert any(v[z]==a[z]-1 for z in win)
        for j in range(4):
            v=profile(8,cap[:j]+cap[j+1:])
            assert min(a[z]+v[z]-z.bit_count() for z in range(16))==5

def adj(F,n):
    G=[set() for _ in range(n)]
    for e in F:
        for v in e:G[v].update(set(e)-{v})
    return G

def connected(G,S):
    R={min(S)}
    while True:
        U=R| (S & set.union(*(G[x] for x in R)))
        if R==U:return U==S
        R=U

def check_connectivity(F,n):
    G=adj(F,n)
    B=set(range(4,n))
    assert all(len(G[v]&B)>=2 for v in range(4))
    assert connected(G,B) and all(connected(G,B-{v}) for v in B)
    mins=[min(len(set.union(*(G[v] for v in U))-set(U)) for U in C(B,j))
          for j in range(1,len(B)+1)]
    print('neighborhood minima',mins)
    assert min(mins)>=4
    if n==11:
        Z=set.union(*(G[v] for v in {0,1,4,5,6}))
        assert Z==set(range(11))-({3} if F==H1 else set())
        assert F==H0 or len(G[3]&Z)>=2

def test_base():
    from math import gcd
    for j,X in enumerate(T):
        F=E[j//2]
        m,w=((143,60),(119,30))[j//2]
        assert X[j%2]==m and X[1-j%2]==0
        assert X[2+j%2]==2*m-w and X[3-j%2]==2*m-2*w
        assert min(X)==0 and max(X)==2*m-w and len(set(X))==11
        assert gcd(m,15*60)==1 and w%15==0
        assert len({X[i]+X[k] for i,k in C(range(11),2)})==55
        AP={tuple(sorted((a,b,c))) for a,b in C(range(11),2) for c in range(11)
            if X[a]+X[b]==2*X[c]}
        assert AP==set(F)
        Z=X[2:]
        assert len({x%m for x in (0,)+Z})==10
        sums=[x+y for x,y in combinations_with_replacement(Z,2)]
        assert [s for s in sums if s%m==0]==[2*m]
        assert {(s-x)//m for s in sums for x in Z if (s-x)%m==0}=={0,2}
        assert Counter(Counter(sum(F,())).values())=={1:2,2:2,3:7}
        assert len({p for e in F for p in C(e,2)})==27
        if j%2==0:check_connectivity(F,11)
    for cap in CAPS:check_connectivity(cap,8)
    R=[0,1,2,4,8]
    C15=[(x,y) for x,y in combinations_with_replacement(R,2)]
    clash=[((a,b),(c,d)) for (a,b),(c,d) in C(C15,2) if (a+b-c-d)%15==0]
    assert set(clash)=={((0,(2*a)%15),(a,a)) for a in R[1:]}

def build(word,cap=0):
    assert word and set(word)<=set('0123') and cap in (0,1)
    V=[Q(0),Q(1)]
    scale=15
    F=[]
    k=[0,1]
    for symbol in word:
        x,y=(V[i] for i in k)
        j=int(symbol)
        A=T[j]
        m=max(A[:2]);scale*=m
        R=(k if A[0]==0 else k[::-1])+list(range(len(V),len(V)+9))
        F.extend(tuple(R[v] for v in e) for e in E[j//2])
        V.extend(x+(y-x)*u/m for u in A[2:])
        k=[R[3-j%2],R[2+j%2]]
        assert 2*V[k[1]]-V[k[0]]==2 and V[k[1]]==max(V)
    endpoints=[0,1]+k
    P=[V[endpoints[i]] for i in ORDERS[cap]]
    y=[sum(2**(3-j)*P[(i+j)%4] for j in range(4))/15 for i in range(4)]
    R=endpoints+list(range(len(V),len(V)+4))
    V+=y
    F.extend(tuple(R[i] for i in e) for e in CAPS[cap])
    assert all(scale%x.denominator==0 for x in V)
    return [int(scale*x) for x in V], {tuple(sorted(e)) for e in F}

def verify(word,cap=0,full=False):
    V,F=build(word,cap);n=len(V)
    assert n==9*len(word)+6 and len(F)==n-2 and len(set(V))==n
    pairs={V[a]+V[b]:(a,b) for a,b in C(range(n),2)}
    assert len(pairs)==n*(n-1)//2
    assert {tuple(sorted((i,*pairs[2*x]))) for i,x in enumerate(V) if 2*x in pairs}==F
    assert len({p for e in F for p in C(e,2)})==3*len(F)
    assert Counter(Counter(v for e in F for v in e).values())=={2:6,3:n-6}
    if full:
        assert all(len({abs(V[i]-V[j]) for i,j in C(U,2)})>=5 for U in C(range(n),4))
        G=adj(F,n)
        assert all(connected(G,set(range(n))-set(cut)) for cut in C(range(n),3))
    return V,F

def main():
    test_base()
    check_profile()
    trials=0
    for j in range(1,6):
        for w in product('0123',repeat=j):
            for cap in (0,1):
                V,F=verify(''.join(w),cap,j<=2)
                trials+=1
                if j==1:
                    rem=set(F)
                    for S in C(range(15),5):
                        uncovered=[e for e in F if set(e).isdisjoint(S)]
                        assert uncovered
                        if len(uncovered)==1:rem.discard(uncovered[0])
                    assert not rem
    print("coordinate checks",trials)
    if len(sys.argv)>1:
        word=sys.argv[1]
        cap=int(sys.argv[2]) if len(sys.argv)>2 else 0
        V,F=verify(word,cap)
        print('n, edges, tau, h:',len(V),len(F),4*len(word)+2,5*len(word)+4)
        print('coordinates:',V)
        print('triples:',sorted(F))
    print('ring v21 PASS')
if __name__=='__main__':main()
