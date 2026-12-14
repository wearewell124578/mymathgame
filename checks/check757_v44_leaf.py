"""Draft 44, the leaf case. Run alongside the blocks script and older checks."""
from itertools import combinations
from check757_v44_blocks import g, ok, params, sizes, split, upto
from check757_v41_21 import U, L, label, deg, covers, near, hit


def ten():
    for name,E in [('U',U),('L',L)]:
        E=label(E)
        w,=[x for x,d in deg(E).items() if d==1]
        e,=[e for e in E if w in e]
        F=[f for f in E if f!=e]
        assert len(deg(E))==10 and len(deg(F))==9
        M=covers(F,3)
        assert M and not covers(F,2)
        pts=[x for x,d in deg(F).items() if d==2 and x not in e]
        pairs=[p for p in combinations(pts,2) if not near(F,*p)]
        count=0
        for p,q in combinations(pairs,2):
            if set(p).isdisjoint(q):
                count+=1
                assert any(C & hit(p) and C & hit(q) for C in M)
        assert count==3
        print('Ten-point',name,'pair choices',count)


def main():
    ten()
    lower={(3,47),(14,36),(25,25)}
    assert sizes((50,46,22),3)==lower|{(50,)}
    assert sizes((46,41,20),3)=={(10,36)}
    assert sizes((48,44,21),3)=={(48,),(3,45),(12,36),(14,34),(23,25)}
    assert sizes((52,49,23),3)=={(52,)}
    for n,m,t in [(45,43,20),(52,49,23)]:
        assert params(n,m,t)==(6,9) and g(n,m,t) in (27,29)
        assert not upto((n,m-1,t),3)
        assert params(n,m-1,t)==(1,5)
        assert not ok(n-3,m-2,t-1)
        assert sizes((n-2,m-3,t-1),2)==(set() if n==45 else lower|{(50,)})
    for n,m,t in [(48,45,21),(52,50,23)]:
        assert g(n,m,t) in (51,53)
        assert not ok(n+1,m+2,t+1)
        assert not ok(n-1,m,t) or (n-1,m,t)==(47,45,21)
        assert ok(n-3,m-2,t-1)==(n==48)
        assert not upto((n-3,m-3,t-1),4)
        assert not upto((n-3,m-3,t-1),2)
        assert (n-4,m-5,t-2) in [(44,40,19),(48,45,21)]
        assert (n-5,m-5,t-2) in [(43,40,19),(47,45,21)]
    assert sizes((53,47,23),3)=={
        (3,50),(17,36),(3,3,47),(3,14,36),(3,25,25),(14,14,25)}
    for p in split((53,47,23),2):
        assert sorted(n-m for n,m,t in p)==[2,4]
    assert {tuple(b[0] for b in p) for p in split((55,50,24),2)}=={
        (3,52),(8,47),(10,45),(14,41),(19,36),(25,30)}
    assert not upto((56,53,25),1)
    for q,h in [((49,46,21),110),((56,54,25),31),((53,51,23),112),
                ((52,49,23),29),((48,45,21),51),((50,46,22),16),
                ((45,41,19),108),((43,40,19),14),((45,42,20),3)]:
        assert g(*q)==h
    assert not ok(43,40,19) and not ok(45,42,20)
    assert [(j,i) for j in (1,2) for i in range(2*j+1)
            if 3*(1+j-i)-(3+2*j-i)>=2]==[(2,0)]
    print('Leaf case PASS')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions.')
    main()
