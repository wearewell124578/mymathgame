"""Erdos #757 draft 13. Finite arithmetic and support for Sections 2, 4, 5, 7.
This is not a check of the symbolic arguments or of the hypotheses.
"""
from itertools import product, combinations
from fractions import Fraction
if not __debug__:raise RuntimeError("Use Python without -O")
assert Fraction(7,13)-Fraction(1075,2001)==Fraction(32,26013)
# Degree and component counts. Upper bounds are strict.
for d in (3,4,5):
    for k,i in product(range(2*d+1),repeat=2):
        for h in range(k+1):
            if 2*k-h+i>2*d or (k==0 and i<2*d):continue
            if 13-3-3*d-3*i+k-1+(d==3)>4*h:
                assert h==i==0 and (k==d or (d==3 and k in (1,2)))
assert 13-3-1-5*(3-1)<0
assert {(i,k) for i in range(1,8) for k in range(8-i)
        if 3-3*i+k-1>0}=={(1,2),(1,3),(1,4),(1,5),(1,6),(2,5)}
# In 5.1 the two ends of each pair are 0,1 and 2,3 respectively.
# A distinguished point can be forbidden only inside a component in
# which its selection cannot be combined with the required endpoints.
for k in (2,3,4):
    for a in product(range(k),repeat=4):
        if len(set(a))<k:continue
        cases=set()
        for c in range(k):
            if not any(len({c,a[i],a[j]})==3 for i in (0,1) for j in (2,3)):
                cases.add(c)
        if k==4:assert not cases
        if k==3:
            assert len(cases)<=1
            for c in cases:assert a[:2]==(c,c) or a[2:]==(c,c)
        if k==2:
            # If a whole pair falls in one block, 2.1 allows it to
            # be hit there together with any one prescribed vertex.
            if a[0]==a[1] or a[2]==a[3]:
                assert any(p==q and any(r!=p for r in others)
                           for p,q,others in ((a[0],a[1],a[2:]),(a[2],a[3],a[:2])))
            else:assert len(cases)*1<3
# Among three leaves there is always a pair that has neither center.
sets=[set(g) for size in range(3) for g in combinations(range(3),size)]
for a,b in product(sets,repeat=2):
    assert any(not set(pair)<=a and not set(pair)<=b for pair in combinations(range(3),2))
# Remaining endpoints after removing the three leaf-related edges.
for total in (3,4):
    for i in range(total+1):
        for k in range(total-i+1):
            cap=8-3*i+(k-1)
            assert cap<13
            if k==0 and total!=i:continue
            if 5*k>cap:continue
            if k==1 and [0,5,7,8,9][total-i]>cap:continue
            assert (total,i,k)==(3,0,1)
for n,m,t in [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]:
    assert 15*(3*n+3*m+1-13*t)==13*(3*n+4*m+2-15*t)+7*(n-m)-n-11
print('degree, claw, block patterns, leaf pairs, endpoint counts and identity PASS')
