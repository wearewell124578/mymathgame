"""Erdos #757. Strict potential thresholds for k=18, Sections 5-9.
The checks cover arithmetic. Graph-theoretic deductions are in the proof.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def potentials(n, m, c, t):
    p = 3*n + 3*m + c - 13*t
    z = 3*n + 4*m + 2*c - 15*t
    w = 3*p-z
    f = 18*w - 3*z
    assert f == 21*w - 9*p == 99*n+78*m+12*c-387*t
    return p, z, w, f


def move(dn, dm, dc, dt, lost=0):
    return potentials(dn, dm, dc, dt)[-1] + lost


def star(j, b, i=0, used=1, loss=1):
    return move(-1-i, -j, b-1, -used, loss)


def edge(b, g=0):
    return move(-g, -1, b-1, 0, 1)


def global_checks():
    # All positive caps are strict upper bounds, including 8 for X.
    # Input lemmas of Sections 2-4, with thresholds verified there.
    X, exact, unique = 8, 18, 27
    compatible, k22, k22_first = 33, 66, 75
    two_bad, three_bad = 209, 239
    bad_leaf, one_bad, bad_deg2 = 164, 176, 218
    assert -star(1,2,used=0)==bad_leaf
    assert -star(1,1,used=0)==one_bad
    assert -star(2,4,used=0)==bad_deg2
    assert -move(1,1,0,1,1)==two_bad
    assert -move(2,2,0,1,3)==30
    assert -move(0,1,0,1,3)==306

    # 5. Small d or P are handled separately.
    assert 7*21-13*3==108 and 24*21-13*9==387
    assert 11*21+13*X==335
    assert 108>21*4 and 387>335
    for d,p in ((4,1),(2,2)):
        lower = 108*d+387*p-335
        assert lower>=21*18 and lower-21*d>=21*16
    assert X+9+9==26<2*21
    for d in (2,3):
        for w in (0,1):
            n=7*d-11+24-13*w
            if (d,w)==(2,1):
                assert n==14 and 5*(21*w-9-X+1)>n
            else:
                assert n>18 and n-d>16
    # 5.1. Split one or two shared vertices.
    assert [X+move(l,0,1,0,l) for l in (1,2)]==[120,220]
    assert 120<bad_leaf and 220<min(2*bad_leaf,three_bad,387)
    assert 220-two_bad==11<exact<compatible
    assert 220+move(1,1,0,1,2)==12<exact
    assert potentials(1,1,0,1)[1]==-8
    # 5.2-5.3. Split points, compression and a good vertex.
    split=X+star(3,2)
    assert split==k22_first
    assert split-2*30==15<exact
    assert split-63==12<exact
    assert split+star(2,1,2)==10<exact
    assert X+move(3,1,1,1,3)==11<compatible
    assert potentials(-1,-3,1,-1)[1]==2
    assert potentials(2,2,0,1)[1]==-1
    assert potentials(-3,-2,0,-1)[1]==-2
    J=X+star(3,1)
    assert J==63
    assert J+edge(3)==10<exact and J+edge(2)<0
    assert J+star(2,1,2)<0
    assert potentials(-1,-3,0,-1)[1]==potentials(0,-1,2,0)[1]==0
    # 6. For one block and a leaf, at most one old mark was lost.
    assert [X+move(-3,-6,b-1,-2,2) for b in (1,2)]==[19,31]
    assert 19<unique and 31<compatible
    assert X+move(-3,-6,0,-2,1)==exact
    assert X+move(-5,-6,0,-3,3)==209<three_bad<387
    # 7. Add an edge using exactly two terminals on one arm, one on the other.
    U=J+move(-3,-3,0,-2,2)
    assert U==308 and potentials(-3,-3,0,-2)[1]==9
    assert X+move(-4,-5,0,-2,4)==0
    # 7.1. Splitting a common vertex only needs compatibility.
    assert U+star(1,1,1,used=0)==compatible
    assert [U+star(2,b,used=0) for b in range(1,5)]==[54,66,78,90]
    assert U+star(2,2,used=0)==k22
    assert X+move(-3,-6,1,-2,4)==compatible
    # 7.2. First show the leaf is unique, then recompute from X.
    assert U+move(1,0,0,1,1)==21<unique
    assert X+move(-3,-6,0,-2,1)==exact
    # 7.3. A dispensable edge would split V into exactly three blocks.
    V=U+star(2,1,used=0)
    assert V==54 and V+edge(2)<0 and V+edge(3)==1
    assert V+star(3,1,1)==10<exact
    assert X+move(-7,-11,0,-4,3)==X
    assert X+move(-7,-11,0,-4,3-11)==X-11<0
    assert V+star(3,2,1)==22<min(compatible,unique)
    for spokes in range(3):
        assert 2+2+2-(1+spokes)>=3
        assert 2+2+spokes-(1+spokes)>=3
    # 7.4 and 8.1.
    assert U+star(1,1,used=0)==132
    assert J+star(3,2,1)==31<compatible
    # 8.3. Ring deletions lose no marks.
    assert X+move(-8,-8,0,-4,0)==140<bad_leaf
    caps=[X+move(-7,-9,b-1,-4,0) for b in (1,2,3)]
    assert caps==[149+12*b for b in (1,2,3)]==[161,173,185]
    assert all(cap<th for cap,th in zip(caps,(bad_leaf,one_bad,bad_deg2)))
    assert max(caps)<387 and max(caps)-99<bad_leaf
    # 9. F(H) is a multiple of three.
    assert potentials(-3,-6,0,-2)==(-1,-3,0,9)
    assert 18%3==0 and -3+move(-3,-6,0,-2,1)==7<X
    assert 3*(-3+6)==9 and move(-3,-6,0,-2,-9)==0
    print("k=18, Sections 5-9: arithmetic PASS")


if __name__ == "__main__":
    global_checks()
