"""Draft 43 section 4.3.1. Draft 42 runner separately verifies assignments,
the 7-edge replacement, and the three simultaneous forbidden configurations."""
from collections import Counter
from itertools import product,combinations
from check757_v42_incompat import exact,marks,deg
assert __debug__
# Alternate definition: after removing a degree-two root, the two remaining
# pairs are distance at least three in the resulting adjacency graph.
def checker(E):
    V=set().union(*E)
    out=set()
    for x in V:
        star=[s-{x} for s in E if x in s]
        if len(star)!=2:continue
        L,R=[set.union(s,*(b for b in E if x not in b and b&s)) for s in star]
        if not L&R:out.add(x)
    return out
counts=Counter()
for E in exact():
    if len(E)!=7:continue
    assert len(deg(E))==10
    for e in E:
        B=[b for b in E if b!=e]
        Q=checker(list(map(set,B)))
        assert Q==set(marks(B))
        counts[len(Q)]+=1
assert counts=={0:24,1:4}
print('Mark counts after deleting one edge in ten-point blocks:',counts)
a,b,c,t=38,29,9,147
assert 11-b+2*c+1==1 and 11-b+2*c-3<0
assert 11+(a+1)+c==59<68
assert 11+2*(a+1)+c==98<2*57 and 98-4==94
assert 98-2*(a+b)+3*c+2<0 and 98-(t-a-b-1)==19
assert 11+3*a+b+c-t==16 and 16-4<14
assert 11-2*a-3*b+t+5==0
assert 11-2*a-3*b+t+c==4
assert (11-3*a-3*b+2*t+3)==107
assert 107-2*a-b+1==3 and 107-a-2*b+1==12
assert 11-3*a-2*b+t+6<0
assert 11-4*a-5*b+2*t+4==12
assert 40-b==11 and 11-4*a-4*b+2*t+2==39<41
assert 9*a+6*b+c-3*t-9>11
assert 107-8*a-10*b+4*t+5==106 and 106<115==t-b-3
assert 106-2*a-b+1==2
print('Boundary calculations passed')
