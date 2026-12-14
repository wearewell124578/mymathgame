"""Erdos #757 draft 40. Exact arithmetic in Sections 2 to 4, k=14.
Tests also cover the two-block allocation, the four cross-edges,
and the use of the interface inequality. They do not certify induction.
Run with CPython 3.10+ without -O. No local dependencies.
"""
from itertools import combinations, product
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def delta(n,m,c,tau,loss=0):
    w = 6*n+5*m+c-24*tau
    z = 3*n+4*m+2*c-15*tau
    omega = 14*w-3*z+4*c+loss
    assert omega == 75*n+58*m+12*c-291*tau+loss
    return w,z,omega


def f(*args):
    return delta(*args)[2]


def star(j,b,i=0,used=1,loss=1):
    return f(-1-i,-j,b-1,-used,loss)


def arithmetic():
    assert f(3,1,1,1)==4
    assert [star(3,b) for b in range(1,7)]==[43,55,67,79,91,103]
    assert [star(2,b) for b in range(1,5)]==[101,113,125,137]
    assert [star(2,b,0,0) for b in range(1,5)]==[-190,-178,-166,-154]
    assert [star(1,b,0,0) for b in (1,2)]==[-132,-120]
    assert [star(j,2*j,0,0) for j in (1,2,3)]==[-120,-154,-188]
    assert [f(0,-1,b-1,0,1) for b in (1,2,3)]==[-57,-45,-33]
    assert [f(n,m,0,1,l) for n,m,l in ((1,1,2),(1,1,1),(2,2,3),
                                        (1,2,4),(0,1,3))]==[
                                            -156,-157,-22,-96,-230]
    # 3.1
    assert 53+star(3,6)==156<2*120 and 53+star(3,3)==120
    assert 53+star(3,4,2)<0
    assert 74+star(2,4)<2*120 and 74+star(2,2,1)<120
    assert 19+star(2,2)==132 and 19+star(2,1)==120
    for top in (21,29,33):
        assert top+star(3,2,1)<=13<19 and top+star(2,2)<=146<154
        assert top+star(2,1)+star(1,2,0,0)<=14<19
        assert top+star(3,1,1)<=1<4
        assert top+star(2,1)+star(1,1,0,0)<=2<4
    assert delta(-2,-3,1,-1)==(-2,-1,-21)
    assert 21+2*4==29
    # 3.2, 3.3
    assert 157+star(2,3,0,0)<0
    assert 41+star(2,2)==154 and star(2,1,2)==-49
    assert 173+star(1,1,0,0)==41 and 187+star(1,1,0,0)==55
    assert 187+star(1,1,0,0,0)==54
    assert 173+star(2,2,0,0)<0 and 187+star(2,2,0,0,0)==8
    assert 187+star(2,3,0,0)==21
    for top,unavail,compat in [(60,173,21),(74,187,29)]:
        assert top+star(2,2)==unavail
        assert top+star(2,1,2)<compat
        assert top+star(2,1,1)<120
        assert top-33<=41 and top-45<=compat and top<=75-1
    assert 56+star(3,4,2)<0 and 56-49==7
    assert delta(-3,-2,0,-1)==(-4,-2,-50)
    assert 50+4==54
    # 4.1, 4.2
    assert star(1,1,1,0)==-207
    assert 208+star(2,2,0,0)-22==8
    assert [208+star(2,b,0,0) for b in range(1,5)]==[18,30,42,54]
    for b in range(5):
        assert f(-3,-3,b-1,-2,2)==173+12*b
        assert 53+173+12*b<291
        if b>=3:
            assert 53+173+12*b<120*b
    assert 53+173+24==250<157+120
    assert f(6,3,1,2)==54
    assert 53+185-150<120 and 53+185-75==163
    assert delta(-3,-2,0,-1,1)==(-4,-2,-49) and 53-49==4
    # 4.3
    assert 23+55-4==74 and 74-49==25<29 and 74+101-157==18<20
    assert 74-57==17 and 23+185==208
    assert delta(-7,-6,0,-3)==(0,0,0)
    assert delta(-4,-5,0,-2,1)==(-1,-2,-7)
    assert 19+f(-3,-3,0,-2,1)==203 and 19-7==12
    assert 15+f(1,0,1,0,1)==103
    assert 15+f(2,0,1,0,2)==179<187
    assert 179-157==22 and 22-4<20
    assert f(-2,-3,1,-1,5)==-16
    assert f(-3,-2,0,-1,5)==-45
    assert 14+f(-4,-4,0,-2,2)==66<67
    assert 67+101-157==11 and 67-57==10
    for b in range(1,4):
        for i in range(5):
            if 3*b+2*i<=8:
                assert b<=2 and i<=2
    # 4.4
    assert 72+101-157==16 and 72-57==15
    assert 10+star(3,1)+f(-3,-3,0,-2,2)==238
    assert 238-207==31
    assert [238+star(2,b,0,0) for b in range(1,5)]==[48,60,72,84]
    assert 238+star(2,3,1,0)<0
    assert delta(-1,-2,1,0,1)[0]==-15
    print("Integer Omega Sections 2-4 PASS")


def blocks():
    """After removing an unavailable degree-two vertex, let 4 be another
    designated point in block 0. To be conservative, treat the four
    positions as distinct from 4 (a coincidence only helps).
    A singleton can always be chosen. One prescribed point can be chosen
    while hitting an entire nonadjacent pair. Try all incompatibilities
    respecting this rule. In a two-block obstruction, both pairs must be
    split, the designated point must be incompatible with both positions
    in block 0, and block 1's positions must be incompatible.
    """
    hits=Counter()
    for bins in product(range(2), repeat=4):
        if len(set(bins))<2:
            continue
        group=bins+(0,)
        edges=[ij for ij in combinations(range(5),2) if group[ij[0]]==group[ij[1]]]
        for mask in range(1<<len(edges)):
            bad={e for i,e in enumerate(edges) if (mask>>i)&1}
            def compatible(i,j):
                return tuple(sorted((i,j))) not in bad
            def can(S):
                if len(S)<=1:
                    return True
                if len(S)==2:
                    return compatible(*S)
                # No assumptions on three simultaneously selected points.
                return False
            if any(group[Q[0]]==group[Q[1]]==group[t]
                   and not any(compatible(i,t) for i in Q)
                   for Q in ((0,1),(2,3)) for t in range(5)):
                continue
            if any(all(can([i for i in (q,r,4) if group[i]==k]) for k in (0,1))
                   for q,r in product((0,1),(2,3))):
                continue
            assert group[0]!=group[1] and group[2]!=group[3]
            assert all(not compatible(i,4) for i in range(4) if group[i]==0)
            assert not compatible(*[i for i in range(4) if group[i]==1])
            hits[bins]+=1
    assert len(hits)==4
    print("Unavailable-point allocation PASS", sorted(hits.items()))


def four_cross():
    grid=list(product((0,1),(2,3)))
    for q,r in grid:
        fillers={1-q,5-r}
        assert len(fillers)==2
        assert all(fillers.intersection(pair) for pair in grid if pair!=(q,r))
    # Tight union T: removing j edges on z, losing z and i other points.
    for j in (1,2):
        for i in range(2*j+1):
            interface=3*(1+j-i)-(3+2*j-i)
            assert interface==j-2*i<=2
            if 3*(1+j-i)>=7:
                assert j==2 and i==0
    print("Four cross-edges and tight-union interface count PASS")


if __name__=='__main__':
    arithmetic()
    blocks()
    four_cross()
