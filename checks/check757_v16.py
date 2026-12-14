"""Erdos #757 v16. Python 3.10+, run without -O. Integer weights only."""
from itertools import combinations as choose
from collections import Counter
from check757_v14 import local,tau,A,B,C0

if not __debug__: raise RuntimeError('Run without -O')

def calc(F):
    d=Counter(sum(F,()))
    D={x for x in d if d[x]<3}
    p=len(d)-len(D)
    C=12*p+11*len(F)+3*(1-len(D)//3)
    N={x for x in D if 50*tau(tuple(e for e in F if x not in e))<=C}
    slack=C+(0,20,27,31,34)[min(len(N),4)]-50*tau(F)
    return slack,C,D,N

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
        assert calc(F)==(-2,114,{1,4,5,7},{1,4,5,7}) and tau(F)==3
        assert [sum(x in e for e in F) for x in (1,4,5,7,8)]==[1,2,2,1,0]
        types['A']+=1
    elif E==B:
        F=E[1:]
        assert calc(F)==(-1,122,{0,1,2,6,8,9},{6,8}) and tau(F)==3
        assert [sum(x in e for e in F) for x in (1,2)]==[1,1]
        assert all(set(e)&{1,2,9,0,4} for e in F)
        types['B']+=1
    else:
        assert E[:-1]==C0 and E[-1] in ((8,9,10),(8,9,12))
        assert calc(C0)==(-1,168,{1,7,8,9,10,11},{1,7,8}) and tau(C0)==4
        types['C']+=1
assert freq==Counter({40:52,-1:4,7:2,3:2,5:1,59:1,53:1})
assert types==Counter(direct=59,A=1,B=1,C=2)
print('best bounds',sorted(freq.items()))
print('local',sum(freq.values()),dict(types))
print('PASS')
