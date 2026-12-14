"""Independent checks of path gluing and integer relations in draft 41."""
from check757_v41_coupling import transport,C0,C1
from fractions import Fraction as Q
from functools import lru_cache
assert __debug__
C2=Q(3471,50000)
assert C1-C2==Q(11,450000) and C1-C0==Q(13,9000)
@lru_cache(None)
def J(n,t):
    return transport([(j,j+1) for j in range(n)],(0,n)[:t])
for n in range(6,12):
    assert J(n,1)<=n*C0
for n in range(24,33):
    a,b,d=((8,11,5),(10,10,5),(10,11,5),(11,11,5),(10,11,7),
           (11,11,7),(11,11,8),(11,11,9),(11,11,10))[n-24]
    cost=J(a,2)+J(b,2)+J(d,0)
    assert a+b+d==n and cost<=n*(C2 if n<=26 else C0)
    print(n,a,b,d,'per edge',cost/n)
for s in (1,2,3,100):
    n=81*s+3;h=44*s+2
    assert 555711*n+2*98000-10**6*h==1012591*s-136867
    assert 1012591*s-136867+98000==1012591*s-38867
assert 2*457711<1012591-38867<=3*457711
for x,y in [(0,0),(1,0),(2,1),(3,1),(4,2),(6,5),(10,7),(25,23)]:
    # Averages of n and m after independent root deletion.
    assert Q(37*x-15*(x-y),81)==Q(22*x+15*y,81)
assert Q(5,9)-Q(44,81)==Q(1,81)
print('Two-end paths, ordinary paths and short-cycle arithmetic PASS')
