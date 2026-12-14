"""Erdos #757, k=18: exact integer checks for sections 2 through 4.
All upper thresholds on graph potentials are strict.  Marker losses are
upper bounds on R(before)-R(after); negative means a forced gain.
"""
from itertools import product

if not __debug__:
    raise RuntimeError('Run without -O')


def potentials(n, m, c, t):
    P = 3*n + 3*m + c - 13*t
    Z = 3*n + 4*m + 2*c - 15*t
    W = 3*P - Z
    return P, Z, W, 18*W - 3*Z


def move(dn, dm, dc, dt, lost=0):
    return potentials(dn, dm, dc, dt)[-1] + lost


def star(j, b, i=0, used=1, loss=1):
    return move(-1-i, -j, b-1, -used, loss)


def edge(b, g=0):
    return move(-g, -1, b-1, 0, 1)


def basic():
    assert potentials(3,1,1,1) == (0,0,0,0)
    for n,m,c,t in product(range(4), repeat=4):
        P,Z,W,F = potentials(n,m,c,t)
        assert F == 99*n + 78*m + 12*c - 387*t == 21*W - 9*P
        assert W == 6*n + 5*m + c - 24*t
        assert n == 7*(n-m) - 11*c + 24*P - 13*W
    for b in range(4):
        for g in range(4-b):
            assert edge(b,g) == -89-99*g+12*b <= -53
    assert [edge(b) for b in (1,2,3)] == [-77,-65,-53]
    for j in range(1,10):
        for i in range(2*j+1):
            for b in range(2*j+1-i):
                assert star(j,b,i,0) == -110-78*j-99*i+12*b <= -110-54*j
                if j>=4:
                    cap = star(j,b,i,loss=0)
                    assert cap <= 276-54*j-111*i
                    if cap>0:
                        assert j<=5 and i==0 and cap<=60 and b>=j
    assert 276-54*6<0 and 264-66*4==0
    assert [star(j,2*j,used=0) for j in (1,2,3)] == [-164,-218,-272]
    assert [star(3,b) for b in range(1,7)] == [55,67,79,91,103,115]
    assert [star(2,b) for b in range(1,5)] == [133,145,157,169]
    assert [star(2,b,used=0) for b in range(1,5)] == [-254,-242,-230,-218]
    assert [star(1,b,used=0) for b in (1,2)] == [-176,-164]
    assert [move(n,m,0,1,r) for n,m,r in
            [(1,1,2),(2,2,3),(1,2,4),(0,1,3)]] == [-208,-30,-128,-306]
    assert move(-1,0,0,0,4) == -95
    assert move(-1,0,0,0,3) == -96
    print('k=18 section 2: coefficients, stars, edge operations PASS')


def local_losses():
    """Forced local edges only. Any degree two tested below that gains
    another incident edge in a larger graph ceases to be a marker."""
    cases = [
        (['atb','acd','aef','bce','dfg'], 3),
        (['hab','tcd','tef','ace','bdf'], 3),
        (['hab','thu','tvw','uav','bwx'], 3),
        (['hab','thu','taw','uaj','bwx'], 3),
        (['teu','tfv','huv'], 2),
    ]
    for sequence,removed in cases:
        E = list(map(set, sequence))
        assert all(len(e)==3 for e in E)
        assert all(len(e&f)<=1 for i,e in enumerate(E) for f in E[i+1:])
        V = set.union(*E)
        N = {v:set.union(*(e for e in E if v in e))-{v} for v in V}
        for p in set.union(*E[:removed]):
            L = [e-{p} for e in E if p in e]
            if len(L)!=2:
                continue
            assert any(x in N[y] or (N[x]&N[y])-{p}
                       for x,y in product(*L)), (sequence,p)
    print('k=18 sections 3.1 and 3.3: five local marker tests PASS')


def low():
    for b in range(7):
        for i in range(7-b):
            cap = 63+star(3,b,i)
            if cap<=0 or (b==0 and i!=6):
                continue
            assert cap<=178<2*164
            if 2*b-1+i<=6:
                assert cap<=142<164
            if 2*b+i<=6:
                assert i<=1
                if b!=3:
                    assert b in (1,2)
    assert [star(3,b,1) for b in (1,2)] == [-44,-32]
    assert 94+star(2,4)==263<2*164
    assert 94+star(2,2,1)<164
    assert 94+star(2,1,3)<0 and 94+star(2,0,4)<0
    assert 31+star(2,1)==164 and 31+star(2,2)==176
    assert 31+star(3,2,1)<0 and 33+star(3,2,1,loss=0)==0
    assert 33+star(2,2)==178<208 and 178+star(1,2,used=0)==14<164
    assert 33+star(2,1)==166<176 and 166+star(1,2,used=0)==2<31
    assert 33+star(2,1,loss=0)+star(1,2,used=0,loss=0)==0
    assert star(1,1,1,0)==-275
    assert move(1,1,0,1,1)==-209
    assert 63+star(2,1,2)<0 and 63+star(2,2)==208
    assert 63+edge(2)<0 and 63+edge(3)==10<33
    assert 239+star(2,2,used=0)<0 and 239+star(2,3,used=0)==9<33
    assert 239+star(1,1,used=0)==63
    assert 94+edge(3)==41<63 and 94+edge(2)==29<33
    assert 94+edge(1,1)<0
    assert 94+star(2,1,1)==128<164
    assert 94+star(2,1)==227<239 and 94+star(2,2)==239
    assert 94+star(2,1,2)==29<33
    assert 75+star(2,1)==208 and 75+edge(1)<0
    assert 66+star(2,1,2)==1 and 66+star(2,1,2,loss=0)==0
    assert 66+115-2*99<0
    print('k=18 section 3: compatibility and K22 thresholds PASS')


def leaves():
    assert 305+star(1,1,1,0)==30<33 and 305+move(0,1,0,1,3)<0
    assert [305+star(2,b,used=0) for b in range(1,5)]==[51,63,75,87]
    assert 87<99 and 63-30==33
    assert 242+30==272 and 272-254==18
    for b in range(5):
        for i in range(5-b):
            inc = move(-3-i,-3,b-1,-2,2)
            assert inc==233+12*b-99*i
            assert 63+inc<387
            if b==0:
                if i>=3:
                    assert 63+inc<=0
            elif b>=2 or i>=2:
                assert 63+inc<=164*b
            elif i==1:
                assert 63+inc==209
            else:
                assert inc==245
    assert potentials(-3,-3,0,-2)[1]==9
    assert 254-245==9
    assert 18+star(3,2)==85 and 27+star(3,2)==94
    assert 94+star(2,1,2)==29<33
    assert potentials(-7,-6,0,-3)==(0,0,0,0)
    assert 94+star(2,1)-208==19<27
    assert 85+star(2,1)-208==10<18
    assert 94+edge(1)==17<18 and 85+edge(1)==8
    assert 27+245==272 and 272-254==18
    assert potentials(-4,-5,0,-2)==(-1,-2,-1,-12)
    assert 18+move(-4,-5,0,-2,-7)<0
    assert 18+move(-4,-5,0,-2,1)==7<8
    assert 18+move(-4,-5,0,-2,1-7)==0
    assert 78+star(2,1)-208==3<18 and 78+edge(1)==1<18
    assert 78+move(0,-1,0,0,0)==0
    assert 308+star(1,1,1,0)==33
    assert [308+star(2,b,used=0) for b in range(1,5)]==[54,66,78,90]
    assert 90<99 and 66-30==36
    print('k=18 section 4: joint induction and larger K23 threshold PASS')


if __name__=='__main__':
    basic()
    local_losses()
    low()
    leaves()
