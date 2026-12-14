"""Erdos #757, k=21: exact integer checks for sections 1 through 9.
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
    return P, Z, W, 21*W - 3*Z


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
        assert F == 117*n + 93*m + 15*c - 459*t == 24*W - 9*P
        assert W == 6*n + 5*m + c - 24*t
        assert n == 7*(n-m) - 11*c + 24*P - 13*W
    for b in range(4):
        for g in range(4-b):
            assert edge(b,g) == -107-117*g+15*b <= -62
    assert [edge(b) for b in (1,2,3)] == [-92,-77,-62]
    for j in range(1,10):
        for i in range(2*j+1):
            for b in range(2*j+1-i):
                assert star(j,b,i,0) == -131-93*j-117*i+15*b <= -131-63*j
                if j>=4:
                    cap = star(j,b,i,loss=0)
                    assert cap <= 327-63*j-132*i
                    if cap>0:
                        assert j<=5 and i==0 and cap<=75 and b>=j
    assert 327-63*6<0 and 312-78*4==0
    assert [star(j,2*j,used=0) for j in (1,2,3)] == [-194,-257,-320]
    assert [star(3,b) for b in range(1,7)] == [64,79,94,109,124,139]
    assert [star(2,b) for b in range(1,5)] == [157,172,187,202]
    assert [star(2,b,used=0) for b in range(1,5)] == [-302,-287,-272,-257]
    assert [star(1,b,used=0) for b in (1,2)] == [-209,-194]
    assert [move(n,m,0,1,r) for n,m,r in
            [(1,1,2),(2,2,3),(1,2,4),(0,1,3)]] == [-247,-36,-152,-363]
    assert move(-1,0,0,0,4) == -113
    assert move(-1,0,0,0,3) == -114
    print('k=21 section 2: coefficients, stars, edge operations PASS')


def low():
    for b in range(7):
        for i in range(7-b):
            cap = 75+star(3,b,i)
            if cap<=0 or (b==0 and i!=6):
                continue
            assert cap <= 214 < 2*194
            if 2*b-1+i<=6:
                assert cap <= 169 < 194
            if 2*b+i<=6:
                assert i<=1
                if b!=3:
                    assert b in (1,2)
    assert [star(3,b,1) for b in (1,2)] == [-53,-38]
    assert 112+star(2,4)==314<2*194
    assert 112+star(2,2,1)<194
    assert 112+star(2,1,3)<0 and 112+star(2,0,4)<0
    assert 37+star(2,1)==194 and 37+star(2,2)==209
    assert 37+star(3,2,1)<0
    assert star(1,1,1,0)==-326
    assert 75+star(2,1,2)<0 and 75+star(2,2)==247
    assert 75+edge(2)<0 and 75+edge(3)==13<37
    assert 284+star(2,2,used=0)<0 and 284+star(2,3,used=0)==12<37
    assert 284+star(1,1,used=0)==75
    assert 112+edge(3)==50<75 and 112+edge(2)==35<37
    assert 112+edge(1,1)<0
    assert 112+star(2,1,1)==152<194
    assert 112+star(2,1)==269<284 and 112+star(2,2)==284
    assert 112+star(2,1,2)==35<37
    assert 90+star(2,1)==247
    assert 90+edge(1)<0
    print('k=21 section 3: low potentials, compatibility, K22 and K23 PASS')


def leaves():
    assert 362+star(1,1,1,0)==36<37 and 362+move(0,1,0,1,3)<0
    assert [362+star(2,b,used=0) for b in range(1,5)]==[60,75,90,105]
    assert 105<117 and 75-36==39
    assert 287+36==323 and 323-302==21
    for b in range(5):
        for i in range(5-b):
            inc = move(-3-i,-3,b-1,-2,2)
            assert inc==275+15*b-117*i
            assert 74+inc<459
            if b==0:
                if i>=3:
                    assert 74+inc<=0
            elif b>=2 or i>=2:
                assert 74+inc<=194*b
            elif i==1:
                assert 74+inc==247
            else:
                assert inc==290
    assert potentials(-3,-3,0,-2)[1]==9
    assert 302-290==12
    assert 21+star(3,2)==100 and 33+star(3,2)==112
    assert 112+star(2,1,2)==35<37
    assert potentials(-7,-6,0,-3)==(0,0,0,0)
    assert 112+star(2,1)-247==22<33
    assert 100+star(2,1)-247==10<21
    assert 112+edge(1)==20<21 and 100+edge(1)==8
    assert 33+290==323 and 323-302==21
    assert potentials(-4,-5,0,-2)==(-1,-2,-1,-15)
    # Case 3 after ruling out a leaf, and the four separate terminals.
    assert 21+move(-4,-5,0,-2,-7)<0
    assert 21+move(-4,-5,0,-2,1)==7<8
    assert 21+move(-4,-5,0,-2,1-7)==0
    print('k=21 section 4: four terminals and joint leaf induction PASS')


def global_checks():
    # All positive caps are strict upper bounds, including 8 for X.
    # Input lemmas of Sections 2-4, with thresholds verified there.
    X, exact, unique = 8, 21, 33
    compatible, k22, k22_first = 37, 75, 90
    two_bad, three_bad = 247, 284
    bad_leaf, one_bad, bad_deg2 = 194, 209, 257
    assert -star(1,2,used=0)==bad_leaf
    assert -star(1,1,used=0)==one_bad
    assert -star(2,4,used=0)==bad_deg2
    assert -move(1,1,0,1,2)==two_bad
    assert -move(2,2,0,1,3)==36
    assert -move(0,1,0,1,3)==363

    # 5. The only low (d,P) corner has W=0.
    assert 7*24-13*3==129 and 24*24-13*9==459
    assert 11*24+13*X==368
    assert 129>24*4 and 459>368
    for d,p in ((3,1),(2,2)):
        lower = 129*d + 459*p - 368
        assert lower >= 24*18 and lower-24*d >= 24*16
    assert X+9+6==23<24 and 7*2-11+24==27
    # 5.1. One or two shared vertices.
    assert [X+move(l,0,1,0,l) for l in (1,2)]==[141,259]
    assert 141<bad_leaf and 259<min(2*bad_leaf,three_bad,459)
    assert 259-two_bad==12<exact<compatible
    assert potentials(1,1,0,1)[1]==-8
    # 5.2-5.3. Split points, compression and a good vertex.
    split=X+star(3,2)
    assert split==87<k22_first
    assert split-2*36==15<exact
    assert split-k22==12<exact
    assert split+star(2,1,2)==10<exact
    assert X+move(3,1,1,1,3)==11<compatible
    assert potentials(-1,-3,1,-1)[1]==2
    assert potentials(2,2,0,1)[1]==-1
    assert potentials(-3,-2,0,-1)[1]==-2
    J=X+star(3,1)
    assert J==72<k22
    assert J+edge(3)==10<exact and J+edge(2)<0
    assert J+star(2,1,2)<0
    assert potentials(-1,-3,0,-1)[1]==potentials(0,-1,2,0)[1]==0
    # 6. Two nonadjacent good vertices and four cross adjacencies.
    assert [X+move(-3,-6,b-1,-2,2) for b in (1,2)]==[19,34]
    assert 19<exact and 34<compatible
    assert X+move(-5,-6,0,-3,3)==245<three_bad<459
    # 7. Four unavailable terminals and the two disjoint blocks.
    U=J+move(-3,-3,0,-2,2)
    assert U==362 and potentials(-3,-3,0,-2)[1]==9
    assert U+star(1,1,1,used=0)==36<compatible
    assert [U+star(2,b,used=0) for b in range(1,5)]==[60,75,90,105]
    assert X+move(-3,-6,1,-2,4)==36<compatible
    assert X+move(-3,-6,1,-2,1)==unique
    # 7.2. Splitting an endpoint to a leaf.
    assert U+move(1,0,0,1,1)==exact
    # 7.3. In one block we gain eleven marks, in two at most four are lost.
    V=U+star(2,1,used=0)
    assert V==60<-edge(3)
    assert V+star(3,1,1)==7<X
    assert V+star(3,1,1)-11<0
    assert V+star(3,2,1)==22<compatible
    assert V+star(3,2,1)-1==exact
    assert X+move(-7,-11,0,-4,5-11)==7-11
    assert X+move(-7,-11,1,-4,4)==exact
    # 7.4 and 8.1. Add a single edge to U in both cases.
    assert U+star(1,1,used=0)==153
    assert U+move(0,1,0,1,3)==-1<0
    assert J+star(3,2,1)==34<compatible
    # 8.3. Rings.
    assert X+move(-8,-8,0,-4,4)==168<bad_leaf
    caps=[X+move(-7,-9,b-1,-4,4) for b in (1,2,3)]
    assert caps==[192,207,222]
    assert all(cap<th for cap,th in zip(caps,(bad_leaf,one_bad,bad_deg2)))
    assert max(caps)<459 and max(caps)-117<bad_leaf
    # 9. F(H) is a multiple of three, F(G) is initially at most seven.
    assert potentials(-3,-6,0,-2)==(-1,-3,0,9)
    assert 21%3==0 and -3+move(-3,-6,0,-2,1)==7<X
    assert 3*(-3+6)==9 and move(-3,-6,0,-2,-9)==0
    print("k=21, Sections 5-9: arithmetic PASS")


def rounding():
    from fractions import Fraction as Q
    assert Q(83,153) == Q(13,24)+Q(1,1224) > Q(418,771)
    assert 83*62+57 == 34*153+1
    assert next(n for n in range(1,63) if (83*n+57+152)//153 > (418*n+288+770)//771)==62
    for n,h in [(27,16),(51,29),(62,35),(75,42)]:
        assert (83*n+57+152)//153 == h
        assert Q(83*n+57,153) == Q(13*n+9,24)+Q(n-3,1224)
    print("k=21 constants and finite rounding PASS")


if __name__ == "__main__":
    basic()
    low()
    leaves()
    global_checks()
    rounding()
    print("v37 arithmetic PASS")
