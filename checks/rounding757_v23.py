"""Verify the finite identities used in the v23 addendum. Python 3.10+."""
from itertools import combinations
if not __debug__:raise SystemExit("Run with assertions enabled")
V=[0,15,51,3,7,13,32,14,23]
names='abcdxyuvw'
def mask(s):
    return sum(1<<names.index(i) for i in s)
L=['axv','bxw','cyu','byv','dyw','uvw']
E=set(map(mask,L))
assert all(len({abs(i-j) for i,j in combinations(T,2)})>=5 for T in combinations(V,4))
assert E=={sum(1<<i for i in J) for J in combinations(range(9),3)
           if sum(V[t] for t in J)==3*sorted(V[t] for t in J)[1]}
def cover(S):return all(S&e for e in E)
g=[]
for s in range(16):
    k=min(t.bit_count() for t in range(32) if cover(s+(t<<4)))
    a,b,c,d=[(s>>i)&1 for i in range(4)]
    assert 2*k<=6-a-b-c-b*d
    if not b*d and 2*k==6-a-b-c-b*d:assert (a+b+c)%2==0
    g.append(k)
assert min(s.bit_count() for s in range(512) if cover(s))==3
assert cover(mask('uvw'))
P={mask(S):w for S,w in zip(['','ab','ac','bc','d','bd','acd','abcd'],[3,3,1,3,3,1,3,1])}
assert sum(P.values())==18
for i in range(4):assert sum(w for s,w in P.items() if s>>i&1)==8
assert sum(w for s,w in P.items() if s&10==10)==2
assert [g[s] for s in P]==[3,2,2,2,3,2,2,1]
assert sum(g[s]*w for s,w in P.items())==41
for n in range(9):
    assert (8*n+1)//18==4*n//9
    assert ((4*n+1)//9>4*n//9)==(n==2)
print('All 16 states checked. Worst case 41/2 attained. All nine residues checked. h = 6.')
