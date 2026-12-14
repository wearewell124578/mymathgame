"""Finite arithmetic and cover checks for both versions of draft 11.
Python 3.10+, no dependencies. This does not prove the structural lemmas.
"""
from itertools import combinations
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run without -O")

def covers(edges,chosen):
    return all(set(chosen).intersection(e) for e in edges)

def cost(edges,free):
    missing=[e for e in edges if not set(e).intersection(free)]
    pool=set().union(*missing)
    for k in range(len(pool)+1):
        if any(covers(missing,p) for p in combinations(pool,k)):
            return k
    raise AssertionError

# Rectangle: no assumption on which pair of outside positions is bad.
for p,q in combinations(range(7,11),2):
    rect=[(0,1,2),(0,3,4),(0,5,6),(1,3,7),(1,4,8),(2,3,9),(2,4,10),
          (5,p,11),(5,q,12),(6,11,12)]
    assert covers(rect,[0,1,2,5,6])
    assert len(set().union(*rect))==13

# Section 8.2: all seven contacts and all pairs in the smaller component.
E=[(0,1,2),(0,3,4),(1,3,10),(5,6,7),(5,8,9),(6,8,11),
   (2,3,6),(1,7,8),(2,7,12)]
assert covers(E,(0,3,7,8)) and cost(E,[])==4
assert all(cost(E,[x])==3 for x in (0,5))
assert all(cost(E,[x])==4 for x in (4,9,10,11,12))
table={(4,9):(1,2,6),(4,10):(2,5,8),(4,11):(1,2,5),
       (4,12):(1,5,6),(10,12):(0,6,8)}
flip=[5,6,7,8,9,0,1,2,3,4,11,10,12]
for p,t in list(table.items()):
    assert covers(E,p+t)
    table[tuple(sorted(flip[x] for x in p))]=tuple(flip[x] for x in t)
assert len(table)==9
for p in combinations((4,9,10,11,12),2):
    if p in table:
        assert covers(E,p+table[p])
    else:
        assert p==(10,11) and cost(E,p)==4
for n in (3,4):
    for K in combinations((4,9,10,11,12),n):
        component={K[0]}
        for _ in range(4):
            for p in combinations(K,2):
                if p in table and component.intersection(p):
                    component.update(p)
        assert component==set(K)
extended=E+[(10,11,12)]
assert cost(extended,[])==5
assert all(cost(extended,[x])==4 for x in (0,5,4,9))
print("rectangle and paired groups PASS")

for a,b,W,T,gain,R in [(72,71,22,309,Q(166,309),Q(19,2)),
                         (2331,2299,713,10005,Q(1075,2001),Q(123,13))]:
    s=T-a-3*b
    D=T-a-b
    U=a+b-W
    heavy=a+b+s+W
    assert Q(T-a-b,T)==gain
    assert Q(2*b-W,T)==(Q(120,309) if T==309 else Q(777,2001))
    assert 10*(a+b)>4*T and 10*(a+b)+U>5*T
    assert 4*T-6*a-9*b < D
    assert 4*T-6*a-9*b+W < min(2*U,D+s)
    assert 5*T-9*a-10*b < heavy and 9*a+10*b>4*T
    # Express P as alpha*Z + beta*d - gamma*n - k.
    alpha=Q(T,15)
    beta=4*alpha-b
    gamma=7*alpha-a-b
    k=2*alpha-W
    assert gamma>0 and beta/gamma==R and alpha>k
    assert beta>7*gamma and 2*beta-3*gamma==k
    print("ratio",gain,"scale",R,"coefficients",alpha,beta,gamma,k)
assert Q(166,309)-Q(29,54)==Q(1,5562)
assert Q(1075,2001)-Q(166,309)==Q(1,68701)
assert Q(1075,2001)-Q(29,54)==Q(7,36018)

# Exact linear identities. Test each coefficient on an integral basis.
# Order: x, y, y0, z0, L0, J, F, r.
for i in range(8):
    x,y,y0,z,L,J,F,r=[12*int(j==i) for j in range(8)]
    N1=3*(x+y+z)+L
    N2=(x+y)//2+z
    d=(N1+F+J)//6
    n=3*d+r+N1+N2
    assert 12*n-114*d==3*x+3*y+9*z-L+12*r-13*F-13*J
    assert 13*n-123*d==7*(x+y)//2+10*z-L+13*r-14*F-14*J
    # Exact slack decompositions in the main text and supplement.
    H=4*F+3*(J-z)-x-y+y0
    assert 114*d-12*n==(L-3*y0)+3*H+F+4*J-12*r
    H=3*F+3*(J-z)-10*r-x-y+y0
    slots=2*(L-3*y0)+2*x+y-2*y0
    assert 123*d-13*n==slots//2+4*H+(F-x)//2+3*F//2+2*J+2*z+27*r
print("coefficients and covers PASS")
