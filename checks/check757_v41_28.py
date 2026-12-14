"""Local check for Appendix A.3 of draft 39, used at n=28.
The proof does not need this enumeration: the two nonleaves are compatible.
"""
from collections import Counter
from itertools import combinations
assert __debug__
for label,code,witness in [
    ("U","014 025 123 067 689 784 795",{1,2,6,7}),
    ("L","012 345 678 036 914 925 907",{1,5,6,7})]:
    C=[set(map(int,w)) for w in code.split()]
    degree=Counter(i for e in C for i in e)
    h,=[v for v,d in degree.items() if d==1]
    u,v=sorted(next(e for e in C if h in e)-{h})
    A=C+[{10,11,u},{10,12,v}]
    assert {u,v}<=witness and len(witness)==4
    assert all(e & witness for e in A)
    assert all(any(e.isdisjoint(S) for e in C) for S in combinations(range(10),3))
    print(label,'leaf',h,'pair',u,v,'tau(C)=tau(A)=4',sorted(witness))
for n in (28,35,42):
    d=n//7
    assert n-5-6>10
    assert 2*d+22<39 and 2*d+68<83
print("Ten-point pair test and sizes PASS")
