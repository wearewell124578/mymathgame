"""Erdos 757, small blocks. Python 3.10+, no extra packages or inputs."""
from itertools import combinations as C
from collections import Counter
from functools import lru_cache
from math import lcm
from fractions import Fraction as F

if not __debug__:
    raise SystemExit('Please run without -O.')


def pairs(E):
    return {p for e in E for p in C(e,2)}

def options(n,m):
    # Linearity, fixed first edge, lex order and consecutive new labels.
    choices=list(C(range(n),3))
    def rec(E,z,used,j):
        if z+3*(m-len(E))<n:return
        if len(E)==m:
            yield E;return
        for i in range(j,len(choices)):
            e=choices[i]
            if e[0]>z:break
            if e[1]>z+1 or e[2]>z+2:continue
            if list(x for x in e if x>=z)!=list(range(z,e[2]+1)):continue
            ps=set(C(e,2))
            if ps&used:continue
            yield from rec(E+(e,),max(z,e[2]+1),used|ps,i+1)
    yield from rec(((0,1,2),),3,{(0,1),(0,2),(1,2)},1)
# canonical labeling by refining vertex colors

def perm(E,p):
    return tuple(sorted(tuple(sorted(p[v] for v in e)) for e in E))

def canon(E,n):
    V=range(n)
    inc=[[tuple(x for x in e if x!=v) for e in E if v in e] for v in V]
    def rec(colors):
        while True:
            prof=[(colors[v],tuple(sorted(tuple(sorted((colors[x],colors[y]))) for x,y in inc[v]))) for v in V]
            lut={s:i for i,s in enumerate(sorted(set(prof)))}
            nxt=tuple(lut[s] for s in prof)
            if nxt==colors:break
            colors=nxt
        if len(lut)==n:return perm(E,colors)
        cell=min((c for c in range(len(lut)) if colors.count(c)>1),key=colors.count)
        return min(rec(colors[:v]+(n,)+colors[v+1:]) for v in V if colors[v]==cell)
    return rec((0,)*n)

def masks(E):
    return tuple(sum(1<<x for x in e) for e in E)

def iscover(E,s):
    return all(a&s for a in E)

@lru_cache(None)
def sets(n,j):
    return tuple(sum(1<<x for x in s) for s in C(range(n),j))

def missing(E,n,j):
    """Bitmask outside all covers of size j. Return -1 if no cover exists."""
    s=(1<<n)-1
    ed=masks(E)
    found=False
    for z in sets(n,j):
        if iscover(ed,z):
            found=True;s&=~z
            if not s:return 0
    return s if found else -1

def ok(E,n):
    # Sparsity for 1-3 edges is automatic by linearity. Then forbid F7.
    ed=masks(E)
    for i in range(4,len(E)+1):
        for e0 in C(ed,i):
            u=0
            for e in e0:u|=e
            if u.bit_count()<i+2:return False
    for a,b in C(E,2):
        if set(a)&set(b):continue
        for v in set(range(n))-set(a+b):
            if sum(any(x in e for x in a) and any(x in e for x in b) for e in E if v in e)==3:return False
    return True


def cores():
    for m in (7,8):
        seen=set();s=Counter()
        for H in options(10,m):
            s['all']+=1;ed=masks(H)
            if any(iscover(ed,x) for x in sets(10,3)):continue
            s['tau']+=1
            h=canon(H,10)
            if h in seen:continue
            seen.add(h)
            if ok(h,10):
                s['ok']+=1
                yield h
        print(m,s,flush=True)

def arms(H):
    """Attach vertex 10, retaining each forced old vertex b as a mark."""
    ps=sorted(set(C(range(10),2))-pairs(H))
    for deg in range(1,10-len(H)):
        for S in C(ps,deg):
            if len(set(sum(S,())))<2*deg:continue
            G=H+tuple((*p,10) for p in S)
            f=missing(G,11,4)
            if f<0 or f>>10!=1 or f.bit_count()<2:continue
            if not ok(G,11):continue
            for b in range(10):
                if f>>b&1: yield S,b

def rectangles(H):
    """Attach two marked extensions, test the fourth deletion as well."""
    A=list(arms(H))
    if len(A)<2:return
    for (S,b),(D,y) in C(A,2):
        if b==y or set(S)&set(D) or len(H)+len(S)+len(D)>10:continue
        G=H+tuple((*p,10) for p in S)+tuple((*p,11) for p in D)
        for e in [()]+([] if len(G)==10 else [((i,10,11),) for i in range(10) if i not in sum(S+D,())]):
            J=G+e
            K=tuple(g for g in J if b not in g and y not in g)
            ed=masks(K)
            if len(K)<7 or any(iscover(ed,z) for z in sets(12,3)):continue
            if ok(J,12):yield canon(J,12)


def three_forced(H):
    for S,_ in arms(H):
        G=H+tuple((*p,10) for p in S)
        if len(G)!=9:continue
        f=missing(G,11,4)
        points=[v for v in range(11) if (f>>v)&1]
        if len(points)>=3 and len(set(C(points,2))-pairs(G))>=2:
            yield canon(G,11)


def realize(E,n):
    assert len(E)==n-2
    count=Counter(distinct=0,injective=0,valid=0)
    def rec(i,used,mat):
        if i<len(E):
            for v in E[i]:
                if v not in used:
                    row=[(2 if j==v else -int(j in E[i])) for j in range(n)]
                    yield from rec(i+1,used|{v},mat+[row])
            return
        a,b=sorted(set(range(n))-used)
        count['distinct']+=1
        M=[[F(r[u]) for u in sorted(used)]+[F(-r[b])] for r in mat]
        k=n-2
        for j in range(k):
            h=next((h for h in range(j,k) if M[h][j]),None)
            if h is None:
                count['singular']+=1;return
            M[j],M[h]=M[h],M[j]
            M[j]=[x/M[j][j] for x in M[j]]
            for h in range(k):
                if h!=j and M[h][j]:
                    M[h]=[x-M[h][j]*y for x,y in zip(M[h],M[j])]
        sol={a:F(0),b:F(1)}
        sol.update({u:r[-1] for u,r in zip(sorted(used),M)})
        X=[sol[i] for i in range(n)]
        if len(set(X))!=n:return
        count['injective']+=1
        if len({x+y for x,y in C(X,2)})!=n*(n-1)//2:return
        D=lcm(*(x.denominator for x in X))
        count['valid']+=1
        yield [int(x*D) for x in X]
    yield from rec(0,set(),[])
    print('real',count)


def run():
    bases=list(cores())
    assert Counter(map(len,bases))=={7:5,8:73}
    for n,search,size in [(11,three_forced,1),(12,rectangles,2)]:
        candidates=sorted({G for H in bases for G in search(H)})
        print('size',n,'candidates',len(candidates),flush=True)
        assert len(candidates)==size
        for E in candidates:
            print('  edges',E)
            assert len(E)==n-2
            assert not list(realize(E,n))
    print('PASS')
if __name__=='__main__':
    run()
