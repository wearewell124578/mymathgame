"""Extra finite checks for the zero-level proof. Run without -O.
Place beside check757_v14.py.
"""
from collections import Counter
from itertools import combinations, permutations
from check757_v14 import atoms
if not __debug__:
    raise RuntimeError('Run with assertions.')

def list_covers(E,k):
    return [set(C) for C in combinations(sorted(set().union(*E)),k)
            if all(set(C)&set(e) for e in E)]

def check(name,E):
    degree=Counter(sum(E,()))
    w,=[i for i in degree if degree[i]==1]
    leaf,=[e for e in E if w in e]
    z,t=sorted(set(leaf)-{w})
    T={i for i in degree if degree[i]==2 and i not in leaf}
    assert len(T)==5
    C=list_covers(E,4)
    counts=Counter()
    for c in sorted(T):
        if any(c in e and set(e)&set(leaf) for e in E):continue
        family=[D for D in C if {w,c}<=D]
        assert family
        bad=(T-{c})-set.union(*family)
        assert len(bad)==2
        R=[tuple(c if i==w else i for i in e) for e in E]
        for h,r in permutations(sorted(bad)):
            J=R+[(10,11,12),(11,z,h),(12,t,r)]
            if any(len(set(e)&set(f))>1 for e,f in combinations(J,2)):continue
            counts[c]+=1
            terminals={i for i,d in Counter(sum(J,())).items() if d<=2}
            assert terminals=={10,11,12}|(T-{c,h,r})
            opt=list_covers(J,5)
            assert set.union(*(D for D in opt if 10 in D))==set(degree)-{w}|{10}
            print(name,c,h,r,len(opt),sorted(terminals))
    assert counts==({'U':{6:2,8:1,9:1},'L':{1:2,2:2,4:1,5:1}}[name])

if __name__=='__main__':
    for name,E,F in atoms:
        if name in ('L','U'):check(name,E)
    print('v36 exact roots PASS')
