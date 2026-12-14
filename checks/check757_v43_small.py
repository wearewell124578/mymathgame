"""Ceiling comparison, 56-point witness and necessary numerical tests."""
from itertools import combinations
from math import comb
from finite757_v15 import O,copies,dynamic,sidon,exact_tau
assert __debug__
previous=lambda n:(31*n+77)//57
target=lambda n:(5*n+8)//9
assert [n for n in range(1,57) if previous(n)<target(n)]==[47,56]
assert previous(47)==26 and target(47)==27
assert previous(56)==31 and target(56)==32
B=copies([O]*6)
A=sorted(set().union(*B))
assert len(A)==56
count=0
for a,b,c,d in combinations(A,4):
    assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
    count+=1
assert count==comb(56,4)
S=dynamic(B)
assert len(S)==len(set(S))==32 and set(S)<=set(A) and sidon(S)
assert exact_tau(A)==(24,54)
print('Ceiling gaps 47,56. Witness n=56, h=32, quadruples',count)
def T(n,m,c,t):return 15*n+11*m+c-57*t
def profiles(N,t):
    return [(i,c,m,T(N-i,m,c,t)) for i in range(N+1)
            for c in range(1,(N-i)//3+1) for m in range(c,N-i-2*c+1)
            if T(N-i,m,c,t)>=0]
assert profiles(56,25)==[(0,1,54,10)]
assert [p for p in profiles(55,24) if p[2]<=50]==[(0,1,50,8),(0,2,50,9)]
assert 35*56+24*54-129*25==31
assert 6*56+5*54+1-24*25==7 and 3*56+4*54+2-15*25==11
for j in range(1,28):
    assert -15-11*j+2*j-1<=-25
print('56-point counterexample: connected, m=54, maximum degree at most 4.')
