"""Finite checks for the layered weighted supplement, standard library only."""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O")

@dataclass(frozen=True)
class Quad:
    """a + b sqrt(3), represented exactly."""
    a: F
    b: F=F(0)
    def __add__(self,other):
        x=toquad(other)
        return Quad(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self):
        return Quad(-self.a,-self.b)
    def __sub__(self,other):
        return self+(-toquad(other))
    def __rsub__(self,other):
        return -self+other
    def __mul__(self,other):
        x=toquad(other)
        return Quad(self.a*x.a+3*self.b*x.b,self.a*x.b+self.b*x.a)
    __rmul__=__mul__
    def __truediv__(self,other):
        x=toquad(other)
        return self*Quad(x.a,-x.b)*F(1,x.a*x.a-3*x.b*x.b)
    def __rtruediv__(self,other):
        return toquad(other)/self
    def __pow__(self,n):
        assert n>=0
        ans=Quad(F(1))
        for _ in range(n):
            ans=ans*self
        return ans
    def positive(self):
        a,b=self.a,self.b
        if a<0:return b>0 and 3*b*b>a*a
        if b<0:return a*a>3*b*b
        return a>0 or b>0

def toquad(x):
    return x if isinstance(x,Quad) else Quad(F(x))

def numbers():
    r=Quad(F(0),F(1))
    q=2*r-3
    c,t=2-r,r-1
    assert q**2+6*q-3==toquad(0)
    assert c+t==toquad(1)
    assert q==1-2*c and c==(1-q)/2
    assert (q-F(4641,10000)).positive() and (F(46411,100000)-q).positive()
    for j in range(101):
        x=F(j,100)
        assert x+(1-x)*(1-x-q)-q==(x-c)**2
    pi=[1/(1+t),t/(1+t)]
    assert sum(pi)==toquad(1)
    assert pi[0]*t==pi[1] and pi[0]*c+pi[1]==pi[0]
    assert pi[0]*c+pi[1]*t==q
    for n in range(1,6):
        for y in product([0,1],repeat=n):
            k=sum(y)
            mass=toquad(0)
            for m,p in zip([c,t],pi):
                # If u is chosen, use auxiliary probability c, otherwise
                # complement the new roots. The resulting prior is invariant.
                mass+=p*(m*c**k*t**(n-k)+(1-m)*(1-m)**k*m**(n-k))
            assert mass==pi[0]*c**k*t**(n-k)+pi[1]*t**k*c**(n-k)
    assert F(4640,10000)*F(23,24)>F(4,9)
    assert F(4640,10000)*F(500,501)>F(463,1000)
    print("Q(sqrt(3)) square, stationary law and finite bounds PASS")

def inspect(V,E,R):
    # A point is represented by a nonnegative integer in a carry-free base.
    assert len(V)==len(set(V))
    assert len({z for x,z,y in E})==len(E)
    assert set(V)-{z for x,z,y in E}==set(R)
    assert all(len(set(e)&set(f))<=1 for e,f in combinations(E,2))
    S={}
    for x,y in combinations(V,2):
        assert x+y not in S
        S[x+y]=tuple(sorted((x,y)))
    got={(z,S[2*z]) for z in V if 2*z in S}
    assert got=={(z,tuple(sorted((x,y)))) for x,z,y in E}
    for four in combinations(V,4):
        assert len({abs(i-j) for i,j in combinations(four,2)})>=5
    return len(V),len(E),len(R)

def build(level,roots):
    if level==0:
        assert len(roots)==1
        return {roots[0]:F(1)},[]
    # The first layer uses five oriented edges in a 5-cycle.
    # Every higher layer uses one row, hence exactly one more root.
    if level==1:
        rows=[(roots[j],roots[(j+1)%5]) for j in range(5)]
    else:
        rows=[roots]
    weights={x:F(1,len(roots)) for x in roots}
    E=[]
    for u,*R in rows:
        Y=[(u+x)//2 for x in R]
        assert all(2*y==u+x for x,y in zip(R,Y))
        w,e=build(level-1,Y)
        assert set(w).isdisjoint(weights)
        weights.update({x:v/len(rows) for x,v in w.items()})
        E.extend(e)
        E.extend((u,y,x) for y,x in zip(Y,R))
    assert sum(weights.values())==level+1
    return weights,E

def minimum(w,E):
    @lru_cache(None)
    def solve(G):
        if not G:return F(0)
        return min(w[x]+solve(tuple(e for e in G if x not in e)) for x in G[0])
    return solve(tuple(E))

def samples():
    for level in range(1,5):
        den=2**level
        R=[den*(2*den+1)**k for k in range(level+4)]
        w,E=build(level,R)
        size=inspect(sorted(w),E,R)
        tau=minimum(w,E)
        print('level',level,'(n,m,d)',size,'weight',sum(w.values()),'tau_w',tau)
        assert (2*Quad(0,1)-3-tau/(level+1)).positive()
    # More than one row, sharing new roots along a 5-cycle.  Each row
    # contributes a one-layer graph.  This table need not have discrepancy (1).
    R=[4*9**i for i in range(25)]
    w={r:F(1,25) for r in R}
    E=[]
    for i in range(5):
        u=R[i]
        G=[R[(i+1)%5],*R[5+4*i:9+4*i]]
        Y=[(x+u)//2 for x in G]
        old,e=build(1,Y)
        assert set(old).isdisjoint(w)
        w.update({x:v/5 for x,v in old.items()})
        E.extend(e)
        E.extend((u,y,x) for x,y in zip(G,Y))
    assert sum(w.values())==3
    assert inspect(sorted(w),E,R)==(75,50,25)
    # Among the 2^5 patterns on shared roots, minimize every row separately.
    states={}
    for a,b in product([0,1],repeat=2):
        forced={R[j] for j,f in enumerate([a,b]) if f}
        live=tuple(tuple(x for x in e if x not in R[:2]) for e in E[:10] if not forced.intersection(e))
        states[a,b]=minimum(w,live)
    tau=min(sum(F(a,25)+states[a,b] for a,b in zip(bits,bits[1:]+bits[:1]))
            for bits in product([0,1],repeat=5))
    assert (2*Quad(0,1)-3-tau/3).positive()
    print("two levels with overlapping rows: (75,50,25), tau_w",tau)

if __name__=="__main__":
    numbers()
    samples()
    print("layered weighted examples PASS")
