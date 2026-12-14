"""Elementary potential and budget checks for draft 14. Python 3.10+."""
from itertools import product
if not __debug__:raise RuntimeError("Run without -O")

def P(n,m,t,c=1):
    return 3*n+3*m+c-13*t
def Z(n,m,t,c=1):
    return 3*n+4*m+2*c-15*t

for n,m,t,c in product(range(4),repeat=4):
    assert 15*P(n,m,t,c)==13*Z(n,m,t,c)+7*(n-m)-n-11*c

def diff(n,m,t,c):
    return P(n,m,t,c),Z(n,m,t,c)
assert diff(2,2,1,0)==(-1,-1)
assert diff(1,1,1,0)==(-7,-8)
assert diff(-1,0,-1,-1)==(9,10)
assert diff(-1,-4,-1,2)==(0,0)
assert diff(-2,-3,-1,1)==(-1,-1)
assert diff(-3,-2,-1,0)==(-2,-2)
assert diff(3,3,2,0)==(-8,-9)
for k in (1,2,3,4,5,6):
    for i in (1,2):
        assert diff(-3-i,-9,-3,k-1)==(3-3*i+k-1,-3*i+2*k-2)

# The leaves of a tree of size >=2 are counted as follows. a T/L nodes
# of capacity three, b U nodes of capacity one. Each unused port costs
# one position except for the allowances, each attached U costs two.
for t in range(3,20):
    for kind,exempt,delta,constant in [(0,0,0,-4),(1,2,-2,1),(2,1,3,-1)]:
        assert (17 if not kind else 10)+delta<=7*t+constant
        for a,b in product(range(24),repeat=2):
            if a+b<2 or a==0:continue
            ports=3*a+b-2*(a+b-1)
            if ports<0 or t<max(0,ports-exempt)+2*b:continue
            assert 7*(a+b)+3+delta<=7*t+constant

rows=set()
for z,limit in [(1,107),(2,127)]:
    for d in range(2,limit+1):
        n=7*d-11+13*z
        if n>limit:break
        m=n-d
        t=(3*n+3*m+1)//13
        assert (P(n,m,t),Z(n,m,t))==(0,z)
        assert t==3*d+(1 if z==1 else 7)
        rows.add((n,m,t))
    print("Z",z,"n limit",limit,"d range",2,d-1)
assert len(rows)==29
print("parameter triples",len(rows),"PASS")
