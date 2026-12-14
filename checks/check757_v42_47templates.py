"""Finite checks for absence of O and M in the 47-point branch."""
from collections import Counter
from itertools import combinations

def triples(a):
    return [(x,(x+y)//2,y) for x,y in combinations(a,2) if (x+y)%2==0 and (x+y)//2 in a]

def covered(E,X):
    return all(set(e)&set(X) for e in E)

def proof():
    O=(0,49,75,83,98,101,117,119,121,159,269)
    M=(0,136,200,243,246,249,272,286,298,323,400,528,596,1056)
    for S,v,N,Y,T in (
       (O,49,9,8,[98,101,119]),(M,0,12,10,[243,286,323,528])):
        e=triples(S)
        assert len(e)==N and Counter(sum(e,())).most_common(1)==[(v,4)]
        pairs=[tuple(x for x in t if x!=v) for t in e if v in t]
        outside=set(sum(pairs,()))
        core=[t for t in e if v not in t and t!=(136,596,1056)]
        pts=set(sum(core,()))
        assert len(pts)==Y
        q=core[:1]
        while True:
            u=[t for t in core if set(t)&set(sum(q,()))]
            if len(u)==len(q):break
            q=u
        assert q==core
        assert sorted(p for p in pts if sum(p in t for t in core)+int(p in outside)<3)==T
        if S==O:
            assert set(pairs)=={(75,101),(83,117),(0,98),(159,269)}
            for t in combinations(pts,3):
                assert not ({98,101}<=set(t) and covered(core,t))
            for t in ((98,101,83,117),(98,101,117,159)):
                assert covered(core,t) and all(set(p)&set(t) for p in ((75,101),(83,117),(98,159)))
            assert covered(core,(98,119,159))
            assert 35*35+24*32-129*15==58
        else:
            assert set(pairs)=={(136,272),(200,400),(298,596),(528,1056)}
            assert (136,596,1056) in e
            table=[(528,243,323,298),(528,286,200,246),(286,243,400,298),(286,323,272,249)]
            assert all(covered(core,row) for row in table)
            assert all(any(set(t)<=set(row) for row in table) for t in combinations(T,2))
            assert covered(core,T+[298])
            assert 35*33+24*33-129*15==12
            assert 35*33+24*33-129*14==141
    print("O, M local edge lists, covers and 47-point arithmetic PASS")
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable assertions")
    proof()
