"""Erdos 757 v39. Four endpoints. Adapted from v35_global check_six."""
if not __debug__: raise RuntimeError("Do not disable assertions")
from collections import Counter
from itertools import combinations,product,permutations 
def canon(t,P):
    # t[i] is the current representative of slot i. Further merging is allowed.
    groups={}
    for i,j in enumerate(t): groups.setdefault(j,set()).add(i//4)
    counts=Counter(t)
    if any(counts[k]!=len(g) for k,g in groups.items()):return
    pairs=[frozenset((t[i],t[i+1])) for i in range(0,16,2)]
    if len(set(pairs))!=8:return
    extra={frozenset(t[j] for j in e) for e in P}
    if any(len(e)!=3 for e in extra):return
    if any(a<=e for a in pairs for e in extra):return
    # Extra edges might coincide after further merging. If they already
    # have two common vertices, the two remaining slots must be identified.
    for a,b in combinations(extra,2):
        if len(a&b)==2:
            p,q=a^b
            if groups[p]&groups[q]:return
    counts.update(set(x for e in extra for x in e))
    if max(counts.values())>3:return
    return tuple(t),tuple(sorted(tuple(sorted(e)) for e in extra))

def realize(curr,abc):
    t,P=curr
    def fuse(arr,more=()):
        out=list(t)
        for g in arr:
            merged={out[x] for x in g}
            y=min(merged)
            out=[y if x in merged else x for x in out]
        state=canon(out,P+more)
        if state:yield state
    def free(v):
        return t.count(t[v])==1 and not any(t[v] in e for e in P)
    def slot(a):
        for i in (4*a,4*a+2):
            if i==4*a+2 and all(free(v) for v in range(4*a,4*a+4)):continue
            yield i
            if not (free(i) and free(i+1)):yield i+1
    A,B,C=abc
    for a,b,c in product(slot(A),slot(B),slot(C)):
        yield from fuse([(a,b,c)],((a^1,b^1,c^1),))
    for A,B,C in (abc,(B,A,C),(C,A,B)):
        for a,aa,b,c in product((4*A,4*A+1),(4*A+2,4*A+3),slot(B),slot(C)):
            yield from fuse([(a,b),(aa,b^1),(a^1,c),(aa^1,c^1)])

def verify(trips):
    states={(tuple(range(16)),())}
    totals=[]
    for x in trips:
        states={y for s in states for y in realize(s,x)}
        totals.append(len(states))
    print("bad triples", trips,totals)
    assert totals==[13,333,526]
    return states
states=verify([(0,1,2),(0,1,3),(0,2,3)])
def edges(t,P):
    return [tuple([100+i//4,t[i],t[i+1]]) for i in range(0,16,2)]+list(P)
def canonical(st):
    t,P=st
    ES=edges(t,P)
    best=None
    for ord in permutations([101,102,103]):
        V={v:i for i,v in enumerate((100,)+ord)}
        E=[tuple(sorted(e))for e in ES if e[0] not in V]
        arms=[[tuple(x for x in e if x!=v)for e in ES if v in e]for v in V]
        def rec(a,map0,out):
            nonlocal best
            if a==len(arms):
                w=out+tuple(sorted(tuple(sorted(map0[x]for x in e)) for e in E))
                if best is None or w<best:best=w
                return
            for u,v in permutations(arms[a]):
                for xx,yy in product(permutations(u),permutations(v)):
                    m=map0.copy()
                    for x in xx+yy:m.setdefault(x,len(m))
                    o=out+tuple(m[x]for x in xx+yy)
                    if best is not None and o>best[:len(o)]:continue
                    rec(a+1,m,o)
        rec(0,{},())
    return best

def check_final(state):
    t,P=state
    old=Counter(t)
    deg=old.copy()
    deg.update({x for e in P for x in e})
    assert min(deg.values())>=2
    # No two old vertices can still coalesce, even if extra edges later agree.
    for x,y in combinations(old,2):
        if old[x]+old[y]+int(any(x in e or y in e for e in P))>3:continue
        X=[p for p in P if x in p]
        Y=[p for p in P if y in p]
        assert len(X)==len(Y)==1
        if X==Y:continue
        assert any(old[z]>=2 and z not in Y[0] for z in X[0]) or any(old[z]>=2 and z not in X[0] for z in Y[0])
    return canonical(state)
result=Counter(check_final(s)for s in states)
assert result=={
    (0,1,2,3,0,2,1,4,1,3,4,5,2,4,3,5):304,
    (0,1,2,3,0,2,1,4,0,5,1,3,2,4,3,5):192,
    (0,1,2,3,0,4,1,5,0,6,2,7,2,8,4,5,(1,4,6),(3,7,8)):30,
}
for shape,count in result.items():
    print(count,shape)
patterns='A01 A23 B04 B15 C06 C27 D28 D45 146 378'.split()
for x,cover in zip('35678','023B4 A45C8 AB67D 02B47 A14C8'.split()):
    assert len(set(cover))==5 and x in cover and set('ABCD')&set(cover)
    assert all(set(cover)&set(e) for e in patterns)
assert 106-35*8-24*10+129*4==102
assert 106-35*8-24*10+129*3<0
print('third pattern covers and costs verified')

def check_thresholds():
    for g in range(107):
        assert g-35 < 83 and g < 2*59 and g < 35+3*24
        assert g+24-129 <= 1
        remaining=g-8*35-10*24+4*129
        assert remaining-2*35-24<=8
        assert g+70-2*129 < 0
        assert g+35-129+70 < 83
        assert g+70-129+46==g-13
        assert g+35-59 < 83
        assert g+70-83==g-13
        assert g+35<83+59
        assert g+70-83<94 and g-70-2*24 < 0
        assert g-70-4*24+129 < 70
        assert g-70-3*24+129==g-13
    for g in range(96):
        assert g-2*35-24<=1
        assert g-35-2*24+2*35+2*24-129 <=1
        assert g-59+46<83
    assert 35*40+24*37-129*17==95
    print('four-point induction and corollary budgets verified')

check_thresholds()

def exact_obstruction(edges,roots):
    # Test linear equations over Q. One representative per choice of midpoints.
    from fractions import Fraction
    counts=Counter()
    for mids in product(*edges):
        if len(set(mids))!=len(edges):
            continue
        if roots and len({0,1,2}&set(mids))!=1:
            continue
        rows=[[Fraction(2 if i==mid else -int(i in e)) for i in range(10)]
              for e,mid in zip(edges,mids)]
        piv=[]
        for col in range(10):
            n=len(piv)
            j=next((j for j in range(n,len(rows)) if rows[j][col]), None)
            if j is None:
                continue
            piv.append(col)
            rows[n],rows[j]=rows[j],rows[n]
            rows[n]=[z/rows[n][col] for z in rows[n]]
            for i,r in enumerate(rows):
                if i!=n and r[col]:
                    rows[i]=[x-r[col]*y for x,y in zip(r,rows[n])]
        free=[j for j in range(10) if j not in piv]
        values=[tuple(-rows[piv.index(i)][j] if i in piv else int(i==j) for j in free)
                for i in range(10)]
        if len(set(values))<10:
            counts['repeated point']+=1
            continue
        sums={tuple(x+y for x,y in zip(a,b)) for a,b in combinations(values,2)}
        if len(sums)<45:
            counts['repeated sum']+=1
            continue
        if any(tuple(x+y for x,y in zip(values[a],values[b]))==tuple(2*x for x in values[c])
               for a,b in combinations(range(10),2) for c in range(10)
               if c not in (a,b) and {a,b,c} not in map(set,edges)):
            counts['extra progression']+=1
            continue
        counts['survivor']+=1
    return counts


def triples(s):
    return [tuple(map(int,t)) for t in s.split()]


core=triples('012 034 135 245')
outer=exact_obstruction(core+triples('637 648 659 789'),False)
inner=exact_obstruction(core+triples('367 389 468 579'),True)
print('peripheral, arbitrary roles',outer)
print('through center, two designated roots',inner)
assert outer==Counter({'repeated point':132,'repeated sum':138})
assert inner==Counter({'repeated point':4,'repeated sum':8})
