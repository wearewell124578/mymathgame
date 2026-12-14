"""Direct verification of the examples in Erdos #757 v38, Python 3.10+.
Eleven-point pattern and map from anonymous submission 7bkzb8,
https://www.erdosproblemaday.com/submission/7bkzb8, as in v15.
"""
from itertools import combinations, combinations_with_replacement
from math import comb
from sys import argv
from finite757_v15 import copies, dynamic, exact_tau, O
if not __debug__:raise RuntimeError('Run without -O')

from fractions import Fraction

def lower(N):
    return 2 if N==3 else (70*N+50+128)//129

assert Fraction(70,129)-Fraction(83,153)==Fraction(1,6579)
assert Fraction(48,129)-Fraction(57,153)==Fraction(-3,6579)
assert [n for n in range(129) if (70*n+48+128)//129<lower(n) or n==3]==[3,38]
assert all(9*lower(n)>=5*n for n in range(1,47))
assert 9*lower(47)-5*47==-1
assert lower(38)==22 and (70*38+48+128)//129==21
assert 94-24*4==-2 and 3<3*2 and 7*2-11==3
for n in range(3,65):
    for d in range(2,n):
        m=n-d
        for t in range(1,m+1):
            g=35*n+24*m-129*t
            f0=99*n+78*m+12-387*t
            assert 3*g==f0+6*(d-2)
            assert 129*(n-t)-70*n==g+24*d
            assert 3*g==5*n+43*(4*n-9*t)-72*d
            if g<=1 and f0>=0:assert d==2 and f0<=3

V=copies([O]*4)
assert all(len(set(x)&set(y))==2 for x,y in zip(V,V[1:]))
A=sorted(set().union(*V))
assert len(A)==38 and all(type(a) is int for a in A)
N=0
for a,b,c,d in combinations(A,4):
    assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
    N+=1
assert N==comb(38,4)==73815
assert exact_tau(A)==(16,36)
T=sorted(dynamic(V))
assert len(set(T))==len(T)==22 and set(T)<=set(A)
assert len({a+b for a,b in combinations_with_replacement(T,2)})==253
print('n=38 quadruples=73815 m=36 tau=16 Sidon=22 distinct_sums=253')
if '--show' in argv:
    print("A =",A)
    print("Sidon =",T)
print("Finite checks PASS")
