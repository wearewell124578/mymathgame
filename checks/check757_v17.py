"""Erdos #757 v17. Python 3.10+, run without -O. Integer weights only."""
from itertools import product, combinations as choose
from collections import Counter
from check757_v14 import local,tau,A,B,C0

if not __debug__: raise RuntimeError('Run without -O')

# Ordinary cross edges on the three neighbor pairs, Section 6.
pairs=((1,2),(3,4),(5,6))
links=[{a,b} for i,j in choose(pairs,2) for a,b in product(i,j)]
patterns=Counter()
for bits in range(1<<12):
    edges=[e for i,e in enumerate(links) if bits>>i&1]
    claws=[set(t) for t in product(*pairs) if not any(e<=set(t) for e in edges)]
    if not claws or any(sum(bool(e&t) for e in edges)>1 for t in claws):continue
    patterns[len(edges)]+=1
    if len(edges)>1:
        assert len(edges)==2 and len(set.intersection(*edges))==1
        assert tuple(sorted(edges[0]^edges[1])) in pairs
assert patterns==Counter({0:1,1:12,2:12})
print('cross-edge patterns',sorted(patterns.items()))

def calc(F):
    d=Counter(sum(F,()))
    D={x for x in d if d[x]<3}
    p=len(d)-len(D)
    C=9*p+8*len(F)+2*(1-len(D)//3)
    N={x for x in D if 37*tau(tuple(e for e in F if x not in e))<=C}
    slack=C+(0,15,20,23,25)[min(len(N),4)]-37*tau(F)
    return slack,C,D,N

# At a full bipartite crossing, the four third points may repeat diagonally.
# Cases are in the order ac,ad,bc,bd.
for thirds in ((5,6,7,8),(5,6,7,5),(5,6,6,7)):
    K=((0,1,2),(0,3,4))+tuple((i,j,k) for (i,j),k in zip(product((1,2),(3,4)),thirds))
    assert calc(K)==(-2,84,{0,*thirds},{0,*thirds}) and tau(K)==3
print('full crossings PASS')

# Each deleted edge of F7 has an endpoint that shares an old neighbor
# with both of its other endpoints after that edge is removed.
forbidden=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(2,4,6)]
for edge in forbidden:
    nb={v:set().union(*(set(f)-{v} for f in forbidden if f!=edge and v in f)) for v in edge}
    assert any(all(nb[v]&nb[w] for w in set(edge)-{v}) for v in edge)
print('F7 edge deletion PASS')

freq=Counter()
types=Counter()
for E in local():
    best=max(calc(F)[0] for j in range(len(E),max(3,len(E)-3),-1) for F in choose(E,j))
    freq[best]+=1
    if best>=0:
        types['direct']+=1
        continue
    if E==A:
        F=E[:-1]
        assert calc(F)==(-2,84,{1,4,5,7},{1,4,5,7}) and tau(F)==3
        assert [sum(x in e for e in F) for x in (1,4,5,7,8)]==[1,2,2,1,0]
        types['A']+=1
    elif E==B:
        F=E[1:]
        assert calc(F)==(-1,90,{0,1,2,6,8,9},{6,8}) and tau(F)==3
        assert [sum(x in e for e in F) for x in (1,2)]==[1,1]
        assert all(set(e)&{1,2,9,0,4} for e in F)
        types['B']+=1
    else:
        assert E[:-1]==C0 and E[-1] in ((8,9,10),(8,9,12))
        assert calc(C0)==(-1,124,{1,7,8,9,10,11},{1,7,8}) and tau(C0)==4
        types['C']+=1
assert freq==Counter({29:52,-1:4,5:2,2:2,3:1,43:1,39:1})
assert types==Counter(direct=59,A=1,B=1,C=2)
print('best bounds',sorted(freq.items()))
print('local',sum(freq.values()),dict(types))
print('PASS')
