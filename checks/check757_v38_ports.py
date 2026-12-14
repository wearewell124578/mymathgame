"""Erdos 757 v38. Four-port test and the two-basis construction.
Python 3.10+, standard library. Candidate input: JSON list of distinct integers.
A positive result is a sufficient certificate and does not need the assumptions
on induced sets. A negative result is exhaustive for the stated price test
only under those assumptions. It never checks all induced sets.
"""
from itertools import combinations, product
from functools import lru_cache
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys, json
if not __debug__:
    raise RuntimeError("run with assertions enabled")
ALL=15

def edges(A):
    assert len(A)==len(set(A)) and all(type(a) is int for a in A)
    index={a:i for i,a in enumerate(A)}
    sums=set()
    pairs=set()
    E=[]
    for i,j in combinations(range(len(A)),2):
        s=A[i]+A[j]
        assert s not in sums, "equal sums of distinct pairs"
        sums.add(s)
        if s%2==0 and s//2 in index:
            e=(i,index[s//2],j)
            for u,v in combinations(sorted(e),2):
                assert (u,v) not in pairs, "nonlinear AP graph"
                pairs.add((u,v))
            E.append(e)
    return E

def walk(A,E,prices=None):
    hits=[0]*len(A)
    for j,e in enumerate(E):
        for i in e:hits[i]|=1<<j
    cost=[1]*len(A) if prices is None else prices
    @lru_cache(None)
    def opt(mask):
        if not mask:return 0
        e=E[(mask&-mask).bit_length()-1]
        return min(cost[i]+opt(mask & ~hits[i]) for i in e)
    return hits,opt,(1<<len(E))-1

def profile(H,ports):
    hits,opt,full=H
    b=[]
    for S in range(16):
        rem=full
        for j,x in enumerate(ports):
            if S>>j&1:rem &= ~hits[x]
        b.append(S.bit_count()+opt(rem)-opt(full))
    return tuple(b)

def classify(D,b):
    # Ports (x,z,y,t), pairs 01 and 23. Returns DISCOUNTS in twelfths.
    if D<0 or D>=8 or b[15]<2:return None
    if D<=1:
        for i in range(4):
            j=i^1
            if b[15^(1<<i)^(1<<j)]>0 and all(b[(1<<i)|(1<<a)]>0 for a in range(4) if a!=i):
                d=[6]*4
                d[i]=9; d[j]=3
                return tuple(d)
    elif D<=3:
        if all(b[(1<<i)|(1<<j)]>0 for i,j in combinations(range(4),2)):
            return (6,)*4
    else:
        for i,j in product((0,1),(2,3)):
            if min(b[1<<i],b[1<<j],b[(1<<(i^1))|(1<<(j^1))])==0:continue
            if min(b[15^(1<<(i^1))],b[15^(1<<(j^1))])<2:continue
            on=[r for r in (i,j) if b[1<<(r^1)]==0 or b[15^(1<<r)]<=1]
            k=len(on)
            if k==2 and D>=5 or k==1 and D>=6:continue
            d=[6]*4
            for r in on:
                d[r]=9 if k==1 else 8
                d[r^1]=12-d[r]
            return tuple(d)
    return None

def values(d):
    return tuple(sum(a for i,a in enumerate(d) if S>>i&1) for S in range(16))
def score(b,s):
    return max(x-12*y for x,y in zip(s,b))

def profiles():
    # If b comes from a graph, adding one compulsory port costs 0 or 1.
    b=[0]*16
    def rec(S):
        if S==16:
            yield tuple(b);return
        L=[b[S^(1<<j)] for j in range(4) if S>>j&1]
        for r in range(max(L),min(L)+2):
            b[S]=r
            yield from rec(S+1)
    yield from rec(1)

def test_table():
    # Full LP vertices: epigraph plane slopes sit in {-1,0,1}^2.
    # A triangle in that square has twice area <=4, boundary slopes differ by <=2.
    grid={values((12*i//q,12-12*i//q,12*j//q,12-12*j//q))
          for q in range(1,5) for i,j in product(range(q+1),repeat=2)}
    count=positive=0
    for b in profiles():
        J=min(score(b,s) for s in grid)
        for D in range(8):
            if any(D-4*S.bit_count()+9*(S.bit_count()-r)<0 for S,r in enumerate(b)):continue
            d=classify(D,b)
            assert (d is not None)==(12*(D-8)+9*J<0),(D,b,J,d)
            count+=1
            if d is not None:
                assert 12*(D-8)+9*score(b,values(d))<=-3
                positive+=1
    print("integer profiles",count,"positive",positive,"LP test positions",len(grid))

def search(A,show=True):
    A=sorted(A)
    E=edges(A)
    middle={e[1] for e in E}
    roots=sorted(set(range(len(A)))-middle)
    H=walk(A,E)
    tau=H[1](H[2])
    D=4*len(A)-9*tau
    if show:print('n',len(A),'m',len(E),'tau',tau,'D',D,'roots',[A[i] for i in roots])
    if D<0:
        print("Unweighted counterexample");return True
    if D>=8:
        if show:print("D>=8 prevents a four-port violation")
        return False
    tests=0
    for x,y in combinations(roots,2):
        for u,v in combinations(sorted(middle),2):
            for z,t in ((u,v),(v,u)):
                ports=x,z,y,t
                b=profile(H,ports)
                tests+=1
                d=classify(D,b)
                if d is None:continue
                price=[12]*len(A)
                for i,q in zip(ports,d):price[i]-=q
                _,pay,full=walk(A,E,price)
                dw=4*sum(price)-9*pay(full)
                assert dw==12*(D-8)+9*score(b,values(d))<0
                print("SIGNAL", [A[i] for i in ports],"prices /12",[price[i] for i in ports],
                      "b",b,"Dw",F(dw,12))
                return True
    if show:print("No listed sufficient signal in",tests,"pairings")
    return False

def schedule(L):
    def layers(n,h=0):
        if n==1:return []
        return layers(n//2,h+1)+[h]+layers(n-n//2,h+1)
    cuts=layers(L)
    ps=[]
    for h in range(max(cuts,default=-1)+1):
        p=cuts.count(h)+2
        while p in ps or any(p%q==0 for q in range(2,p)):p+=1
        ps.append(p)
    return cuts,ps

def mesh(A,z,t,L):
    """Small numerical realizations only. x=min(A), y=max(A)."""
    A=sorted(A)
    E=edges(A); middle={A[e[1]] for e in E}
    assert set(A)-middle=={A[0],A[-1]} and z!=t and {z,t}<=middle
    cuts,ps=schedule(L)
    rows=list(product(*(range(p) for p in ps)))
    K=len(rows)
    if K*L>300:raise ValueError("use this routine only for small tests")
    W=A[-1]-A[0]
    Q=W**L
    T=2*Q+1
    inp={r:(Q*T**(2*i),Q*T**(2*i+1)) for i,r in enumerate(rows)}
    V=set(); expected=set()
    for j in range(L):
        B={}
        for r,(a,b) in inp.items():
            assert (b-a)%W==0
            v=[a+(x-A[0])*((b-a)//W) for x in A]
            B[r]=(v[A.index(z)],v[A.index(t)])
            V.update(v)
            expected.update((min(v[i],v[k]),v[l],max(v[i],v[k])) for i,l,k in E)
        if j==L-1:break
        h=cuts[j]
        inp={}
        for r in rows:
            s=list(r)
            s[h]=(s[h]-1)%ps[h]
            inp[r]=(B[r][0],B[tuple(s)][1])
    V=sorted(V)
    assert len(V)==K*(L*(len(A)-2)+2)
    got={(V[i],V[l],V[k]) for i,l,k in edges(V)}
    assert got==expected and len(got)==K*L*len(E)
    return len(V),len(got),K

def selftest():
    from finite757_v15 import BASE, CASES, copies
    test_table()
    cuts,ps=schedule(33)
    assert [cuts.count(i) for i in range(len(ps))]==[1,2,4,8,16,1]
    assert ps==[3,5,7,11,19,13] and prod(ps)==285285
    print("L=33 widths",ps,"K",prod(ps))
    mids=sorted({BASE[e[1]] for e in edges(BASE)})
    assert not search(BASE)
    M=(0,136,200,243,246,249,272,286,298,323,400,528,596,1056)
    assert not search(M)
    for n in (42,55):
        assert not search(sorted(set().union(*copies(CASES[n][1]))))
    for L in (2,3,4):
        for i,j in [(0,1),(-1,0),(3,5)]:
            n,m,K=mesh(BASE,mids[i],mids[j],L)
        print("L",L,"K",K,"n",n,"m",m,"three realizations OK")
    print("Four-port checks PASS")

if __name__=="__main__":
    if len(sys.argv)==1:selftest()
    else:search(json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig')))
