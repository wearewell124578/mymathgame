"""Arithmetic and bounded cases for Erdos #757 v36. No proof assistant.
All C values used below mean strict bounds F < C. Ordinary Python 3.10+.
"""
from fractions import Fraction
from itertools import product

if not __debug__:
    raise RuntimeError('Run without -O')


def potentials(n,m,c,t):
    P=3*n+3*m+c-13*t
    Z=3*n+4*m+2*c-15*t
    W=3*P-Z
    return P,Z,W,34*W-3*Z


def move(dn,dm,dc,dt,lost=0):
    """Upper bound on delta F, given a bound lost >= R_before - R_after."""
    return potentials(dn,dm,dc,dt)[-1]+lost


def star(j,b,i=0,used=1,loss=1):
    return move(-1-i,-j,b-1,-used,loss)


def edge(b,g=0):
    return move(-g,-1,b-1,0,1)


def basic():
    assert potentials(3,1,1,1)==(0,0,0,0)
    for n,m,c,t in product(range(3), repeat=4):
        P,Z,W,F=potentials(n,m,c,t)
        assert W==6*n+5*m+c-24*t
        assert F==195*n+158*m+28*c-771*t==37*W-9*P
        assert n==7*(n-m)-11*c+24*P-13*W
        assert 771*(n+c-t)-F==418*(n+c)+288*c+353*c+158*(n-2*c-m)
    assert Fraction(418,771)==Fraction(13,24)+Fraction(1,2056)
    assert Fraction(288,771)==Fraction(9,24)-Fraction(3,2056)
    for n,h in [(27,16),(51,29),(75,42)]:
        assert 13*n+9==24*(h-1)
        assert 771*(h-1)<418*n+288<=771*h
    for b in range(4):
        for g in range(4-b):
            assert edge(b,g)==-185-195*g+28*b<=-101
    assert [edge(b) for b in (1,2,3)]==[-157,-129,-101]
    for j in range(1,10):
        for i in range(2*j+1):
            for b in range(2*j+1-i):
                assert star(j,b,i,0)==-222-158*j-195*i+28*b<=-222-102*j
                if j>=4:
                    cap=star(j,b,i,loss=0)
                    assert cap<=548-102*j-223*i
                    if cap>0:
                        assert j<=5 and i==0 and cap<=140 and b>=j
    # j >= 6 and b <= j-1 have strictly decreasing affine upper bounds.
    assert 548-102*6<0 and 520-130*4==0
    assert [star(3,b) for b in range(1,7)]==[103,131,159,187,215,243]
    assert [star(2,b) for b in range(1,5)]==[261,289,317,345]
    assert [star(2,b,used=0) for b in range(1,5)]==[-510,-482,-454,-426]
    assert [star(1,b,used=0) for b in (1,2)]==[-352,-324]
    assert [move(n,m,0,1,r) for n,m,r in
            [(1,1,2),(2,2,3),(1,2,4),(0,1,3)]]==[-416,-62,-256,-610]
    assert move(-1,0,0,0,4)==-191
    assert move(-1,0,0,0,3)==-192
    print('F coefficients, finite roundings, stars and edge additions PASS')


def low():
    # A fully usable block of a critical deletion touches >=2 removed edges.
    for b in range(7):
        for i in range(7-b):
            cap=127+star(3,b,i)
            if cap<=0 or (b==0 and i!=6):continue
            assert cap<=370<2*324
            if 2*b-1+i<=6:
                assert cap<=286<324
            if 2*b+i<=6:
                assert i<=1
                if b!=3: assert b in (1,2)
    assert [star(3,b,1) for b in (1,2)]==[-92,-64]
    assert 190+star(2,4)==535<2*324
    assert 190+star(2,2,1)<324
    assert 190+star(2,1,3)<0 and 190+star(2,0,4)<0
    assert 63+star(2,1)==324 and 63+star(2,2)==352
    assert 63+star(3,2,1)<0
    assert star(1,1,1,0)==-547
    assert 127+star(2,1,2)<0 and 127+star(2,2)==416
    assert 127+edge(2)<0 and 127+edge(3)==26
    assert 479+star(2,2,used=0)<0 and 479+star(2,3,used=0)==25
    assert 479+star(1,1,used=0)==127
    assert 190+edge(3)==89<127 and 190+edge(2)==61<63
    assert 190+edge(1,1)<0
    assert 190+star(2,1,1)==256<324
    assert 190+star(2,1)==451<479 and 190+star(2,2)==479
    assert 190+star(2,1,2)==61<63
    assert 155+star(2,1)==416
    assert 155+edge(1)<0
    print('Low-potential deletion tests and K22 thresholds PASS')


def leaves():
    assert 598-547==51<63 and 598-352==246<256
    assert [598+star(2,b,used=0) for b in range(1,5)]==[88,116,144,172]
    assert 172<195 and 144<155 and 116<127 and 116-62==54<63
    assert 482+62==544>534 and 534-510==24
    for b in range(5):
        for i in range(5-b):
            inc=move(-3-i,-3,b-1,-2,2)
            assert inc==457+28*b-195*i
            assert 126+inc<771
            if b==0:
                if i>=3: assert 126+inc<=0
            elif b>=2 or i>=2:assert 126+inc<=324*b
            elif i==1:assert 126+inc==416
            else:assert inc==485
    assert 510-485==25
    assert 24+star(3,2)==155 and 49+star(3,2)==180<190
    assert 180+star(2,1,2)==51<63
    assert potentials(-7,-6,0,-3)==(0,0,0,0)
    # Case 2 only needs uniqueness, not exactness.
    assert 180+star(2,1)-416==25<49
    assert 180+edge(1)==23<24
    assert 49+485==534 and 534-510==24
    print('Four unavailable terminals and both leaf inductions PASS')


def global_checks():
    # The two possible X have F < 10.  Z > 0 implies P >= 1.
    assert 7*37-39==220 and 24*37-13*9==771 and 11*37+130==537
    assert 220>4*37 and 2*220+234>18*37 and 2*(220-37)+234>16*37
    assert [10+move(l,0,1,0,l) for l in (1,2)]==[234,430]
    assert 234<324 and 430-416==14<24
    assert 10+star(3,2)==141 and 141-2*62==17<24
    assert 141-127==14<24 and 141+star(2,1,2)==12<24
    assert 10+move(3,1,1,1,3)==13
    assert 10+star(3,1)==113<126 and 113+edge(3)==12<24
    assert 113+edge(2)<0 and 113+star(2,1,2)<0
    assert [10+move(-3,-6,b-1,-2,2) for b in (1,2)]==[21,49]
    assert 10+move(-5,-6,0,-3,3)==403<479
    assert 113+485==598 and 598-610<0
    assert 10+move(-3,-6,1,-2,1)==48<49  # X -> Y plus B
    assert 598+move(1,0,0,1,1)==23<24    # U -> E
    assert 88+star(3,1,1)<0 and 88+star(3,2,1)==24
    assert 113+star(3,2,1)==49
    assert 10+move(-8,-8,0,-4,4)==274<324
    assert [10+move(-7,-9,b-1,-4,4) for b in (1,2,3)]==[311,339,367]
    assert 311<324 and 339<352 and 367<426
    assert 367-195<324
    assert potentials(-3,-6,0,-2)==(-1,-3,0,9)
    assert move(-3,-6,0,-2,1)==10
    assert move(-3,-6,0,-2,-9)==0
    print('Interface, glued leaves, split point, rings, final reduction PASS')


if __name__=='__main__':
    basic()
    low()
    leaves()
    global_checks()
    print('v36 arithmetic PASS')
