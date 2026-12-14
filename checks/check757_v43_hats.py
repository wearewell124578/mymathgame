"""Splitting points, two single-edge caps and leaf pairing. Standard library."""
from itertools import combinations, product
from check757_v42_fortythree import sizes
def g(n,m,t):return 35*n+24*m-129*t
assert __debug__
for n,m,t,val in [(44,39,19,25),(40,35,17,47),(40,34,17,23),(39,33,16,93),
                  (37,33,16,23),(37,32,15,128),(36,30,15,45),
                  (35,31,15,34),(36,33,16,-12)]:
    assert g(n,m,t)==val and val<129
assert 23+46==47+22==69<70
assert 93<59+35 and 93<2*59
assert 45-35==10 and 34<35
assert sizes(40,34,2,4,5)=={(3,37),(10,30),(14,26),(15,25),(17,23)}
assert {(a,b) for pair in sizes(40,34,2,4,5) for a,b in (pair,pair[::-1])
        if a not in (3,14,17,25) and b not in (14,17,25)}=={(37,3),(30,10),(10,30)}
E=list(map(set,'abc def xap xbs xct ydp yeu yfv'.split()))
outside='stuv'
for P in combinations(outside,2):
    assert any(all((set(P)|set(Z))&e for e in E)
               for Z in combinations('abcdefpxy',3))
# All ways that the four leaves can occur together in residual edges.
cnt=0
for f in product(range(4),repeat=4):
    if any(f.count(i)>=3 for i in range(4)):continue
    assert any(f[0]!=f[i] and len({f[j] for j in (1,2,3) if j!=i})==2
               for i in range(1,4))
    cnt+=1
print('Cap profiles, six cover extensions, and',cnt,'leaf assignments passed.')
