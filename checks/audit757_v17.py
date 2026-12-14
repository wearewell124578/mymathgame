"""Integer budget audit for the paper. Does not verify the combinatorial lemmas."""
from fractions import Fraction as F
from itertools import product
if not __debug__: raise RuntimeError('Run without -O')

def P(n,m,c,t): return 3*n+3*m+c-13*t
def Z(n,m,c,t): return 3*n+4*m+2*c-15*t
def W(n,m,c,t): return 9*n+8*m+2*c-37*t
for args in product(range(4),repeat=4):
    n,m,c,t=args
    assert W(*args)==4*P(*args)-Z(*args)
    assert n==7*(n-m)-11*c+13*Z(*args)-15*P(*args)
    assert 37*(n-t)==20*n+8*(n-m)-2*c+W(*args)
assert F(20,37)-F(27,50)==F(1,1850)
assert F(20,37)-F(7,13)==F(1,481)
assert W(3,1,1,1)==Z(3,1,1,1)==0

# Upper bounds after one deletion. Isolated neighbors are counted in i.
def vertex(j,limit,usable=True):
    for i in range(2*j+1):
        for k in range(2*j-i+1):
            if k==0 and i!=2*j: continue
            b=limit+W(-1-i,-j,k-1,-int(usable))
            if b>=0:yield i,k,b

for j in range(1,16):
    assert not list(vertex(j,10+4*j,False))
assert list(vertex(2,19,False))==[(0,4,0)]
assert list(vertex(1,16,False))==[(0,2,1)]
assert list(vertex(2,22,False))==[(0,3,1),(0,4,3)]
assert list(vertex(2,26,False))==[(0,1,1),(0,2,3),(0,3,5),(0,4,7)]
assert list(vertex(1,26,False))==[(0,1,9),(0,2,11),(1,1,0)]

# For each critical degree-2 deletion, at least k-floor(b/15)
# components are fully usable. Two such components would be enough.
def critical2(w):
    return [(i,k,b) for i,k,b in vertex(2,w) if k-b//15<=1]
assert critical2(2)==[(0,1,14),(0,2,16),(1,1,5)]
assert critical2(5)==[(0,1,17),(0,2,19),(1,1,8)]
assert critical2(8)==[(0,1,20),(0,2,22),(1,1,11),(2,1,2)]

def critical_high(j,w):
    for i,k,b in vertex(j,w):
        if any(2*k-h+i<=2*j for h in range(min(k,b//15)+1)):
            # Full matching in the equality k=j when all components usable.
            if k==j and i==0 and b<15:continue
            yield i,k,b
assert list(critical_high(3,2))==[(0,1,6),(0,2,8)]
assert list(critical_high(3,4))==[(0,1,8),(0,2,10),(1,2,1)]
assert not list(critical_high(4,-1))
assert 26-1-6*5<0
print('vertex budgets PASS')

# All noncritical branches, including k=1 at potential eight.
def edge(w):
    return [(g,k,b) for g,k in product(range(4),repeat=2) if k+g<=3
            and (k or g==3) and (b:=w+W(-g,-1,k-1,0))>=0]
assert not edge(3)
assert edge(5)==[(0,3,1)]
assert edge(8)==[(0,1,0),(0,2,2),(0,3,4)]
assert W(1,1,0,1)==-20 and Z(1,1,0,1)==-8
assert W(2,2,0,1)==-3 and Z(2,2,0,1)==-1
assert W(1,2,0,1)==-12
assert W(0,1,0,1)==-29
assert W(-1,-3,1,-1)==6 and W(-3,-2,0,-1)==-6
assert Z(-1,-3,1,-1)==2 and Z(-3,-2,0,-1)==-2
assert W(-3,-3,0,-2)==23 and Z(-3,-3,0,-2)==9
assert W(-4,-6,0,-3)==27 and Z(-4,-6,0,-3)==9
assert W(-1,-2,0,0)==-25 and Z(-1,-2,0,0)==-11
assert Z(-1,-2,1,0)==-9
print('edge and reduction budgets PASS')

# Section 3.2: at least three distinct terminals before removing isolates.
possible=[]
for i,k in product(range(5),repeat=2):
    if i+k>4 or (not k and i<3):continue
    b=3+W(-3-i,-3,k-1,-2)
    assert b<37
    if 15*k>b:continue
    if k and 3-i>k and b<15*(k-1)+20:continue
    possible.append((i,k,b))
assert possible==[(0,1,26)]

# Sections 4 and 6.
assert -1+W(-3,-6,1,-2)==0
assert Z(-3,-6,1,-2)==-1
claws=[(i,k,b) for i in range(1,7) for k in range(8-i)
       if (b:=-1+W(-3-i,-9,k-1,-3))>=0]
assert claws==[(1,k,2*k) for k in range(7)]+[(2,5,1)]
# k=0 would leave just the three selected points and i isolates on nine edges.
claws=[t for t in claws if t[1] or 3+t[0]>=11]
assert claws==[(1,k,2*k) for k in range(1,7)]+[(2,5,1)]
assert 6+W(3,4,0,2)<0
assert 17<2*15
print('leaf and claw budgets PASS',claws)
