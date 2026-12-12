"""Erdos #757, draft 14. Python 3.10+, run without -O.
Imports the v6 atom descriptions and the v13 local enumeration only.
"""
from collections import Counter
from functools import cache
from itertools import combinations as choose
from equality757_v6 import U, M, glue
from check757_v13 import traces, completions, needs, sparse, attach, pairs

ports = [(0,1,2),(3,4,5),(6,7,8)]
T = ports + [(0,3,6),(9,1,4),(9,2,7),(9,5,8)]
L = ports + [(0,3,6),(9,1,4),(9,2,5),(9,0,7)]
R = [(0,1,2),(0,3,4),(0,5,6),(1,3,5),(2,7,8),(4,7,9),(6,8,9)]
atoms = [('edge',[(0,1,2)],[]), ('U',U,[(1,2,3)]), ('R',R,[]),
         ('M',M,[]), ('I31',glue(3,1),[]), ('I13',glue(1,3),[]),
         ('T',T,ports), ('L',L,ports)]

def terminals(name,E,joints):
    d=Counter(sum(E,()))
    vertices=sorted(d)
    assert max(d.values())<=3
    V=[x for x in vertices if d[x]<=2]
    k=(3*len(d)+3*len(E)+1)//13
    assert 13*k==3*len(d)+3*len(E)+1 and 15*k==3*len(d)+4*len(E)+2
    def covers(n):
        return [t for t in map(set, choose(vertices,n)) if all(not t.isdisjoint(f) for f in E)]
    assert not covers(k-1)
    C=covers(k)
    assert C
    mask={x:sum(1<<j for j,t in enumerate(C) if x in t) for x in vertices}
    assert all(mask.values())
    pmap={(x,y):mask[x]|mask[y] for x,y in choose(V,2)
          if all(not(x in f and y in f) for f in E)}
    bad=[]
    trials=0
    for p,q in choose(pmap,2):
        if set(p)&set(q):continue
        hit=pmap[p]&pmap[q]
        seen=[]
        for t in V:
            if t in p+q:continue
            trials+=1
            if not (mask[t]&hit):
                seen.append(t)
                bad.append((set((t,)+p+q),hit))
                assert hit
                for f in joints:
                    assert f in E and sum(bool(hit&mask[x]) for x in f)>=2
        assert len(seen)<=1
    disjoint=0
    for (a,h),(b,g) in choose(bad,2):
        if not a&b:
            disjoint+=1
            assert h&g
    print(name,len(C),trials,len(bad),disjoint)
    return len(bad)

def local():
    for t in traces():
        for E in completions([e for e in t if len(e)>1]):
            if not sparse(E):continue
            Q=needs(E)
            if Q is None:continue
            for H in attach(E,Q):
                if sparse(H) and needs(H) is not None:yield H

@cache
def tau(F):
    if not F:return 0
    return 1+min(tau(tuple(e for e in F if i not in e)) for i in F[0])

def calc(F):
    d=Counter(sum(F,()))
    D={x for x in d if d[x]<3}
    p=len(d)-len(D)
    C=3*(p+len(F))+1-len(D)//3
    N={x for x in D if 13*tau(tuple(e for e in F if x not in e))<C}
    slack=C+(0,5,7,8,9)[min(len(N),4)]-13*tau(F)
    return slack,C,D,N

STAR=((0,1,2),(0,3,4),(0,5,6))
A=STAR+((2,3,5),(2,4,6),(3,6,7),(4,5,8))
B=STAR+((2,3,5),(1,3,7),(4,5,7),(4,6,8),(7,8,9))
C0=STAR+((2,3,5),(1,3,7),(4,5,8),(4,6,9),(2,7,10),(6,8,11))
def equality(E):
    if E==A:
        F=A[:-1]
        assert calc(F)==(0,30,{1,4,5,7},{1,4,5,7})
        assert tau(F)==3 and len(set(sum(F,())))==8
        return 'A'
    if E==B:
        F=B[1:]
        assert calc(F)==(0,32,{0,1,2,6,8,9},{6,8})
        assert tau(F)==3
        d=Counter(sum(F,()))
        assert (d[1],d[2])==(1,1)
        assert all(not {1,2,9,0,4}.isdisjoint(e) for e in F)
        return 'B'
    assert E[:-1]==C0 and E[-1] in ((8,9,10),(8,9,12))
    assert calc(C0)==(0,44,{1,7,8,9,10,11},{1,7,8})
    assert tau(C0)==4
    return 'C'

def build(E,F,flip):
    # 0 is the identified leaf, 5,6,7 stand for p,q,r.
    def side(B,i):
        d=Counter(sum(B,()))
        v=next(x for x in d if d[x]==1)
        a,b=next([x for x in e if x!=v] for e in B if v in e)
        if flip and i==3:a,b=b,a
        code={v:0,a:i,b:i+1}
        for j,x in enumerate(x for x in d if x not in code):
            code[x]=10*i+j
        return [tuple(code[x] for x in e) for e in B]
    return tuple(side(E,1)+side(F,3)+[(5,6,7),(6,1,3),(7,2,4)])

def core(E):
    d=Counter(sum(E,()))
    assert max(d.values())==3 and [x for x in d if d[x]==1]==[5]
    @cache
    def cv(F):
        if not F:return 0,{0}
        options=[]
        for x in F[0]:
            n,sets=cv(tuple(e for e in F if x not in e))
            options.append((n,{h|(1<<x) for h in sets}))
        n=min(k for k,t in options)
        return n+1,set.union(*(t for k,t in options if k==n))
    n,c=cv(E)
    assert 3*len(d)+3*len(E)+1-13*n==1
    pat={x:sum(1<<j for j,h in enumerate(c) if h>>x&1) for x in d}
    assert {x for x in d if not pat[5]&pat[x]}=={6,7}
    V=sorted(x for x in d if d[x]<=2)
    pp={(a,b):pat[a]|pat[b] for a,b in choose(V,2)
        if not any(a in e and b in e for e in E)}
    trials=bad=0
    for p,q in choose(pp,2):
        if not set(p)&set(q):assert pp[p]&pp[q]
        for y in V:
            if tuple(sorted((5,y))) not in pp or len(set((y,5)+p+q))!=6:continue
            trials+=1
            if (pat[y]|pat[5])&pp[p]&pp[q]:continue
            bad+=1
            six=set((5,y)+p+q)
            assert any(set(a)|set(b)==six and
                       all(len(set(a)&set(pair))==1 for pair in ((5,y),p,q))
                       for a,b in choose(E,2))
    return len(c),trials,bad

def check_cores():
    shapes=[('edge',[(0,1,2)]),('U',U),('L',L)]
    for i,(a,A) in enumerate(shapes):
        for b,B in shapes[:i+1]:
            if a=='edge':continue
            for flip in (False,True):
                num,tries,bad=core(build(A,B,flip))
                assert bad==(2 if b=='edge' else 0)
                print(a,b,int(flip),num,tries,bad)

def main():
    if not __debug__:raise RuntimeError('Run without -O')
    print('atom covers trials bad disjoint')
    assert [terminals(*a) for a in atoms]==[0,22,33,4,4,4,48,34]
    print("core left right flip covers trials bad")
    check_cores()
    counts=Counter()
    for E in local():
        assert len(pairs(E))==3*len(E)
        best=max(calc(F)[0] for j in range(len(E),max(3,len(E)-3),-1)
                 for F in choose(E,j))
        if best>0:
            counts['strict']+=1
        else:
            assert best==0
            counts[equality(E)]+=1
    print('local',sum(counts.values()),dict(counts))
    assert counts==Counter(strict=59,A=1,B=1,C=2)
    print('PASS')

if __name__=='__main__':main()
