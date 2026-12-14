"""Finite checks for the perturbed potential argument. Python 3.10+.
Place beside check757_v14.py and its dependencies.
"""
from itertools import combinations, product
from collections import Counter
from fractions import Fraction as F
from check757_v14 import atoms
if not __debug__:
    raise ValueError('Run without -O')

def budgets():
    e=F(1,10**60)
    delta=[10**(j+5)*e for j in range(51)]
    assert delta[-1]+F(1,100)<1
    assert delta[0]>=10000*e and 100*(1+6+36)+1000<=10**5
    for j in range(1,51):
        for k in range(9):
            assert k*delta[j-1]+10**5*e<=delta[j]
    assert 24-13*e-(6-3*e)-(5-3*e)==13-7*e
    assert 2*(5-3*e)-(1-e)-10000*e==9-10005*e>0
    assert (13-7*e)/(24-13*e)-F(13,24)==e/(24*(24-13*e))>0
    assert 2*(7-39*e)-11+2*(24-13*e)-F(13,100)>50
    assert 2*(3-39*e)-11+(24-13*e)-F(13,100)>0
    # Lines in the degree j: a negative intercept at the first relevant j
    # and a negative slope imply negativity for the entire tail.
    for intercept,start in [(6-7,1),(17,6)]:
        slope=-3+(12+20000)*e
        assert slope<0 and intercept+20*e+start*slope<0
    for j in (4,5):
        for i in range(2*j+1):
            for k in range(2*j-i+1):
                upper=18-5*j-6*i+k-1+(20+12*j)*e
                assert upper+10000*k*e<6
                if i or (j==5 and k<=5) or (j==4 and k<3):
                    assert upper+10000*k*e<0
    def changes(n,m,c,t):
        return (6*n+5*m+c-24*t,3*n+3*m+c-13*t,3*n+4*m+2*c-15*t)
    assert changes(-7,-6,0,-3)==(0,0,0)
    assert changes(-3,-6,0,-2)==(0,-1,-3)
    assert changes(-1,-4,2,-1)[:2]==(0,0)
    assert changes(2,2,0,1)[::2]==(-2,-1)
    assert changes(1,1,0,1)[::2]==(-13,-8)
    assert changes(1,2,0,1)[0]==-8
    assert changes(0,1,0,1)[0]==-19
    assert 18*(1+6+36)==774 and 776<10000
    assert -e*(-1+3*3)==-8*e
    print('Exact budget and potential checks passed')

def check_atoms():
    total=0
    for name,E,_ in atoms:
        d=Counter(sum(E,()))
        A={x:{y for e in E if x in e for y in e if y!=x} for x in d}
        for x in d:
            if d[x]!=2: continue
            total+=1
            left,right=[set(e)-{x} for e in E if x in e]
            assert any(v in A[u] or (A[u]&A[v])-{x} for u,v in product(left,right)), (name,x)
        if 1 in d.values(): assert sum(v<=2 for v in d.values())<=8
    assert (len(atoms),total)==(8,68)
    print('atomic degree-two test:',len(atoms),'atoms',total,'vertices')

def canon(t,P):
    # t[i] is the current representative of slot i. Further merging is allowed.
    groups={}
    for i,j in enumerate(t): groups.setdefault(j,set()).add(i//4)
    counts=Counter(t)
    if any(counts[k]!=len(g) for k,g in groups.items()):return
    pairs=[frozenset((t[i],t[i+1])) for i in range(0,24,2)]
    if len(set(pairs))!=12:return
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

def check_six():
    for ex in ((0,0),(0,1),(0,4),(2,4)):
        L=[t for j,a in zip((2,4),ex) for t in combinations((0,1,j,j+1),3) if a in t]
        states={(tuple(range(24)),())}
        totals=[]
        for x in L:
            states={y for s in states for y in realize(s,x)}
            totals.append(len(states))
        print('bad triple tests:',ex,totals)
        assert not states
        assert totals==[13,333,526,16 if ex==(2,4) else 128,0,0]

def check_glue(single):
    E=[set(z) for z in ('sac','sbd','pqr','qab','rcd')]
    W='sqr'+('bd' if single else '')
    def sets(z,n):
        for k in range(n+1):
            for g in combinations(z,k):yield set(g)
    def choices(left,F):
        names='012345' if left else 'ABCDEF'
        a='ac' if left else 'bd'
        for L in sets(F&set(names),2):
            allowed=('s'+a) if len(L)<2 else (a,)
            for j in allowed:yield L,j
    def works(f):
        F=set.union(*f)
        for U,i in choices(True,F):
            for V,j in choices(False,F):
                m=2 if i==j=='s' else 1
                if all(any(all(e&(U|V|D|{a,b}) for e in E+f) for D in sets('pqrsbdac',m)) for a,b in product(i,j)):
                    return True
        return False
    def generate(a='p',U=0,V=0):
        if len(a)==6:
            f=[set(a[i:i+2]) for i in range(0,6,2)]
            if any(P<=e for P in f for e in E):return
            if any(not e&g and all(e&x and g&x for x in f) for e,g in combinations(E,2)):return
            yield a,f
            return
        for z in W:
            if z not in a:yield from generate(a+z,U,V)
        yield from generate(a+str(U),U+1,V)
        if not single:yield from generate(a+chr(65+V),U,V+1)
    count=0
    for a,f in generate():
        count+=1
        # All five unknown positions in one component: choose one endpoint
        # from each of the last two pairs, then respond on the opposite side.
        if not works(f):assert a in ('p01234','pABCDE'),a
    assert count==(592 if single else 656)
    print('glued blocks:',single,count)

if __name__=='__main__':
    budgets()
    check_atoms()
    check_six()
    check_glue(True)
    check_glue(False)
