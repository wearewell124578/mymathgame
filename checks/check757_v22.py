"""Erdos #757, v22. Exact verifier, Python 3.10+, standard library only.
Run python check757_v22.py in the directory containing the JSON certificates.
No numerical solver is required. All probabilities use total mass nine.
"""
from fractions import Fraction as Q
from itertools import combinations as C, product
from pathlib import Path
from math import gcd
from collections import Counter
import json

ROOT=Path(__file__).resolve().parent
if not __debug__:raise SystemExit("Use Python without -O")

def read_file(name):
    return json.loads((ROOT/name).read_text(encoding="ascii"))

def unpack(table):
    d=table[0]
    assert isinstance(d,int) and d>0
    z={}
    for s,t,u in table[1:]:
        assert all(type(a) is int for a in (s,t,u))
        assert (s,t) not in z and u>0
        z[s,t]=Q(u,d)
    return z

def equations(k):
    # Probability rays. The sum of a ray is rescaled to 9.
    n=1<<k
    a=[tuple((s>>i&1) for s in range(n)) for i in range(k)]
    eq=[tuple(9*x-4 for x in row) for row in a]
    iq=[]
    for i,j in C(range(k),2):
        b=tuple(x*y for x,y in zip(a[i],a[j]))
        iq.append(tuple(9*x-1 for x in b))
        iq.append(tuple(3-9*x for x in b))
    for I in C(range(k),3):
        counts=[sum(a[i][s] for i in I) for s in range(n)]
        iq.extend((tuple(9*(x>=2)-2 for x in counts),
                   tuple(3-9*(x==0) for x in counts),
                   tuple(2-9*(x==3) for x in counts)))
    return eq,iq

def vertices(k):
    # Every ray comes with its support in the nonnegative variables:
    # original atom masses and the slacks of all inequalities inserted so far.
    n=1<<k
    rays={tuple(int(j==i) for i in range(n)):1<<j for j in range(n)}
    eq,iq=equations(k)
    for num,row in enumerate(eq+iq):
        upper=[];lower=[];zero=[]
        for x,mask in rays.items():
            h=sum(u*v for u,v in zip(row,x))
            if h==0:zero.append((x,mask))
            elif h>0:upper.append((x,mask,h))
            else:lower.append((x,mask,h))
        masks=list(rays.values())
        full=(1<<len(masks))-1
        absent=[full^sum(1<<j for j,m in enumerate(masks) if m>>i&1)
                for i in range(max(masks).bit_length())]
        def adjacent(support):
            # Intersect the lists of rays zero on every coordinate outside support.
            survivors=full
            for i,g in enumerate(absent):
                if not support>>i&1:
                    survivors&=g
                    if survivors.bit_count()==2:return True
            return survivors.bit_count()==2
        new=dict(zero)
        if num>=len(eq):
            slack=1<<(n+num-len(eq))
            new.update((x,b|slack) for x,b,h in upper)
        for x,b,g in upper:
            for y,c,h in lower:
                if (b|c).bit_count()>num+2:continue
                if adjacent(b|c):
                    z=[g*j-h*i for i,j in zip(x,y)]
                    d=gcd(*z)
                    new[tuple(t//d for t in z)]=b|c
        rays=new
    return sorted(rays)

def dihed(p):
    return min(tuple(p[sum(1<<((s+r*i)%4) for i in range(4) if j>>i&1)]
                     for j in range(16)) for s,r in product(range(4),(1,-1)))

def expand(p,labels):
    V=[0]*(1<<len(labels))
    for i,w in enumerate(p):
        j=sum((i>>x&1)<<u for u,x in enumerate(labels))
        V[j]=w
    return tuple(V)

def cases():
    a,b,c=map(vertices,(2,3,4))
    assert (len(a),len(b),len(c))==(2,27,1899)
    print("polytope vertices",len(a),len(b),len(c),flush=True)
    for p in sorted(set(map(dihed,c))):
        yield 'C4',p,[3,6,12,9],[]
    for p in b:
        yield 'C3',expand(p,[0,1,0,2]),[3,6,12,9],[]
        yield 'Y',p,[3,5,9],[14]
    for p in a:yield 'C2',expand(p,[0,1,0,1]),[3,6,12,9],[]

def verify(p,k,G,E,sol,base=False):
    def ck(x):
        if not x:raise ValueError("invalid")
    for (s,t),w in sol.items():
        ck(0<=s<len(p) and 0<=t<1<<k and w>0)
        ck(all(t&e or s>>i&1 for i,e in enumerate(G)))
        ck(all(t&e for e in E))
    mass=[Q(9*v,sum(p)) for v in p]
    states=[i for i,x in enumerate(mass) if x]
    def event(test):
        d=[Q(0)]*len(p)
        for (s,t),x in sol.items():
            if test(t):d[s]+=x
        return d
    ck(event(lambda t:True)==mass)
    # Same thresholds for every input. Each inequality is convex in (mass, sol).
    def plus(x):return max(0,x)
    for i in range(k):
        a=event(lambda t:t>>i&1)
        ck(sum(a)==4)
        if not base:
            ck(sum(plus(m-2*x) for m,x in zip(mass,a))<=2)
            ck(sum(plus(2*x-m) for m,x in zip(mass,a))<=1)
    for i,j in C(range(k),2):
        a=event(lambda t:(t>>i&t>>j)&1)
        q=sum(a)
        ck(1<=q<=3)
        if not base:
            b=event(lambda t:(t>>i^t>>j)&1)
            c=event(lambda t:not ((t>>i|t>>j)&1))
            ck(sum(plus(m-2*x) for m,x in zip(mass,b))<=2*q)
            ck(sum(plus(4*x-m) for m,x in zip(mass,a))<=4)
            ck(sum(plus(m-4*x) for m,x in zip(mass,c))<=4*(3-q))
    for I in C(range(k),3):
        cnt=[0]*4
        for (s,t),w in sol.items():cnt[sum(t>>i&1 for i in I)]+=w
        ck(cnt[0]<=3 and cnt[3]<=2 and cnt[2]+cnt[3]>=2)

def ap(A):
    V=range(len(A))
    F=[e for e in C(V,3) if sum(A[i] for i in e)==3*sorted(A[i] for i in e)[1]]
    assert len(set(A))==len(A)
    assert len({x+y for x,y in C(A,2)})==len(A)*(len(A)-1)//2
    assert len({p for e in F for p in C(e,2)})==3*len(F)
    return F

def check_tables():
    cert=read_file('fringe22.json')
    lookup={(name,tuple(p)):T for name,p,T in cert}
    assert len(cert)==len(lookup)==388
    cnt=Counter()
    for name,p,G,E in cases():
        sol=unpack(lookup.pop((name,p)))
        verify(p,4,G,E,sol)
        cnt[name]+=1
    assert not lookup
    print('extensions',dict(cnt),flush=True)
    tiles=read_file('tiles22.json')
    assert len(tiles)==15
    for j,(i,X,T) in enumerate(tiles):
        assert len(X)==11 and i==j and len(T)==2
        I=[0,1] if i<2 else [9,10]
        order=I+sorted(set(range(11))-set(I))
        F=ap(X)
        assert len(F)==9 and len(set().union(*map(set,F)))==11
        masks=[sum(1<<order.index(a) for a in e) for e in F]
        for t,p in zip(T,([2,3,3,1],[4,1,1,3])):
            sol=unpack(t)
            assert all(all((s|(w<<2))&e for e in masks) for s,w in sol)
            verify(p,9,[],[],sol)
    print('tile certificates',2*len(tiles),flush=True)

def main():
    check_tables()
    import small757_v22,examples757_v22
    small757_v22.run()
    examples757_v22.run()
    print("ALL V22 CHECKS PASSED")
if __name__=='__main__':main()
