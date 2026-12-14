"""Erdos #757 v18. Finite checks of the proof, Python 3.10+, without -O.
The proof of the reductions is in the text, not inferred from a sample of graphs.
"""
from collections import Counter
from itertools import combinations, product
from fractions import Fraction as Q
if not __debug__: raise RuntimeError('Run without -O')

def P(n,m,c,t):return 3*n+3*m+c-13*t
def Z(n,m,c,t):return 3*n+4*m+2*c-15*t
def W(n,m,c,t):return 6*n+5*m+c-24*t
for v in product(range(4),repeat=4):
    n,m,c,t=v
    assert W(*v)==3*P(*v)-Z(*v)
    assert 24*(n-t)==13*n+5*(n-m)-c+W(*v)
    assert n==7*(n-m)-11*c+13*Z(*v)-15*P(*v)
assert W(3,1,1,1)==Z(3,1,1,1)==0
assert Q(13,24)-Q(20,37)==Q(1,888)
assert 13*4-15-11==26

def vertex(j,w,usable=True):
    for i in range(2*j+1):
        for k in range(2*j-i+1):
            if not k and i!=2*j:continue
            b=w+W(-1-i,-j,k-1,-int(usable))
            if b>=0:yield i,k,b

def high(j,w):
    for i,k,b in vertex(j,w):
        for h in range(min(k,b//10)+1):
            if 2*k-h+i>2*j:continue
            if k==j and h==i==0:continue  # cycle matching
            yield i,k,b,h

assert not list(high(4,-1))
assert -1+17-4*5<0
assert list(high(3,-1))==[(0,1,2,0),(0,2,3,0)]
assert list(high(3,1))==[(0,1,4,0),(0,2,5,0)]
assert list(high(3,2))==[(0,1,5,0),(0,2,6,0),(1,2,0,0)]
assert Z(-2,-3,1,-1)==-1
for j in range(1,12):assert not list(vertex(j,6+3*j,False))
assert list(vertex(1,10,False))==[(0,2,0)]
assert list(vertex(1,12,False))==[(0,1,1),(0,2,2)]
assert list(vertex(2,14,False))==[(0,3,0),(0,4,1)]
assert list(vertex(2,17,False))==[(0,1,1),(0,2,2),(0,3,3),(0,4,4)]
assert list(vertex(1,17,False))==[(0,1,6),(0,2,7),(1,1,0)]
def low(w):  # at most one fully usable component
    return [(i,k,b) for i,k,b in vertex(2,w) if k-b//10<=1]
assert low(1)==[(0,1,9),(0,2,10),(1,1,3)]
assert low(2)==[(0,1,10),(0,2,11),(1,1,4)]
assert low(3)==[(0,1,11),(0,2,12),(1,1,5)]
assert low(5)==[(0,1,13),(0,2,14),(1,1,7),(2,1,1)]
def edge(w):
    return [(g,k,b) for g,k in product(range(4),repeat=2)
            if g+k<=3 and (k or g==3) and (b:=w+W(-g,-1,k-1,0))>=0]
assert not edge(2)
assert edge(3)==[(0,3,0)]
assert edge(5)==[(0,1,0),(0,2,1),(0,3,2)]
for args,delta in [((1,1,0,1),(-13,-8)),((2,2,0,1),(-2,-1)),
                    ((-1,-3,1,-1),(4,2)),((-3,-2,0,-1),(-4,-2)),
                    ((-3,-3,0,-2),(15,9)),((-1,-2,0,0),(-16,-11)),
                    ((-2,-1,0,0),(-17,-10)),((-1,-2,1,0),(-15,-9))]:
    assert (W(*args),Z(*args))==delta
assert W(1,2,0,1)==-8
assert W(0,1,0,1)==-19
leaf=[]
for i,k in product(range(5),repeat=2):
    if i+k>4 or (not k and i<3):continue
    b=2+W(-3-i,-3,k-1,-2)
    assert b<24
    if b<10*k or (k and 3-i>k and b<10*(k-1)+13):continue
    leaf.append((i,k,b))
assert leaf==[(0,1,17)]
print('integer budgets PASS')

f7=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(2,4,6)]
for e in f7:
    def neighbors(t):
        return set().union(*(set(f)-{t} for f in f7 if f!=e and t in f))
    if 0 in e:assert all(len(neighbors(0)&neighbors(t))==2 for t in e if t)
    else:assert 0 in set.intersection(*(neighbors(t) for t in e))
cross=[{(a,b) for a in (0,1) for b in (2,3) if a in e and b in e}
       for e in combinations(range(4),3)]
assert all(len(t)==2 for t in cross)
assert max(len(s) for j in range(5) for s in combinations(cross,j)
           if len(set().union(*s))==2*j)==2
print('F7 deletions and cross-group pairs PASS')

# A third vertex label can occur at most three times. Different x-vertices
# use disjoint slots on E-edges. At length 5 the two exterior x slots coincide.
def labels(length,prefix=()):
    if len(prefix)==length:
        yield prefix
        return
    for v in range(max(prefix,default=-1)+2):
        if prefix and v==prefix[-1] or prefix.count(v)>=3:continue
        yield from labels(length,prefix+(v,))

def window(length,word):
    def x(j):return ('x',j%length)
    def p(j):return ('p',j%length)
    lo=0 if length==4 else -1
    def t(j):return ('t',word[j-lo])
    F=[{x(j),p(j-1),p(j)} for j in range(4)]
    F+=[{x(j),x(j+1),t(j)} for j in range(lo,4)]
    assert all(len(e)==3 for e in F)
    assert all(len(a&b)<=1 for a,b in combinations(F,2))
    assert all(e&{x(0),x(3),p(1),t(1)} for e in F)
    deg=Counter(v for e in F for v in e)
    free={v:(2 if v[0]=='p' else 3)-d for v,d in deg.items()}
    assert min(free.values())>=0
    lost=sum(d==0 for d in free.values())
    D=len(free)-lost
    for k in range(1,D//3+1):
        b=-1+W(-lost,-len(F),k-1,-4)
        assert b<24
        if free[t(1)]:assert b<7+3*free[t(1)]
    if not free[t(1)]:
        assert length>=5 and word[0]==word[2]==word[4]
        return 1
    return 0

for length in (4,5,6):
    cases=[w for w in labels(4 if length==4 else 5)
           if length>=6 or w[0]!=w[-1]]
    forced=sum(window(length,w) for w in cases)
    print('cycle length',str(length) if length<6 else '>=6',
          'patterns',len(cases),'middle third point lost',forced)
for n in (4,5,6):
    cyclic=[w for w in labels(n) if w[-1]!=w[0]
            and all(w[j]==w[(j+2)%n] for j in range(n))]
    if n==4:assert all(max(Counter(w).values())<=2 for w in cyclic)
    if n==5:assert not cyclic
    if n==6:assert cyclic==[(0,1,0,1,0,1)]
assert 2*6+2<40
print('cycle checks PASS')
