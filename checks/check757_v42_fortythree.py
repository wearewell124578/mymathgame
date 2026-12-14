"""Draft 42. Finite arithmetic used for the 43-point subcubic obstruction."""
from itertools import combinations_with_replacement
from check757_v42_wtwo import change, F


def profiles(n,m,c,w,z):
    choices=[]
    for d in range(2,n-m+1):
        for a in range(w+1):
            for b in range(z+1):
                s=7*d-11+8*b-5*a
                if s>n or s<=d or (a+b)%3 or b>4*a:
                    continue
                if a==0 and s not in (3,10,17):
                    continue
                if a==1 and (s,b)!=(14,2):
                    continue
                if (a,b)==(2,4) and s!=25:
                    continue
                t,rem=divmod(11*s-5*d+1-a,24)
                assert rem==0 and 7*s-4*d+2-15*t==b
                choices.append((s,d,a,b))
    rows=[]
    for group in combinations_with_replacement(choices,c):
        if tuple(map(sum,zip(*group)))==(n,n-m,w,z):
            rows.append(tuple(sorted((s,a,b) for s,d,a,b in group)))
    return rows


def sizes(n,m,c,w,z):
    return set(tuple(s for s,a,b in g) for g in profiles(n,m,c,w,z))


def check_profiles():
    assert sizes(40,34,2,4,5)=={(3,37),(10,30),(14,26),(15,25),(17,23)}
    assert sizes(42,36,1,1,2)==set()
    assert sizes(42,36,2,2,4)=={(17,25)}
    assert sizes(42,36,3,3,6)=={(3,3,36),(3,14,25),(14,14,14)}
    assert sizes(38,31,1,0,0)==set()
    assert sizes(38,31,2,1,2)==set()
    assert sizes(38,31,3,2,4)=={(3,10,25),(10,14,14)}
    assert sizes(36,29,2,3,3)=={(3,33),(10,26),(14,22),(17,19)}
    # admissible K22 blocks under the F0 >=66 necessary bound
    def K22(*args):
        return {(s,a,b) for g in profiles(*args) for s,a,b in g if F((a,b))>=66}
    assert K22(38,32,3,7,8)=={(32,7,8),(21,6,6),(10,5,4)}
    assert K22(38,32,2,6,6)=={(35,6,6),(28,6,6),(21,6,6),(24,5,4),(13,4,2)}
    assert K22(42,37,2,7,8)=={(39,7,8),(32,7,8),(34,5,7),(28,6,6),(17,5,4),(6,4,2)}
    assert sizes(35,30,2,2,4)=={(10,25)}
    print("43-point size profiles and K22 thresholds passed")


def arithmetic():
    X=(3,6)
    assert 6*43+5*40+1-24*19==3 and 3*43+4*40+2-15*19==6
    assert 5*3*(43-40)>43
    assert change(X,2,0,1,0)==(16,14)
    for j in range(1,5):
        g=change((16,14),-1,-2,j-1,0)
        assert g==(j-1,3+2*(j-1))
    assert change((16,14),1,1,0,1)==X
    assert change(X,-1,-3,1,-1)==(7,8)
    assert change((7,8),4,4,0,2)==X
    J=change(X,-1,-3,0,-1)
    assert J==(6,6)
    assert [change(J,0,-1,j,0) for j in range(3)]==[(1,2),(2,4),X]
    assert change(J,-3,-2,0,-1)==(2,4)
    U=change(J,-3,-3,0,-2)
    assert U==(21,15) and F(U)==333
    assert change(U,0,1,0,1)==(2,4)
    assert change(U,1,0,0,1)==(3,3)
    assert change(U,1,0,1,1)==(4,5)
    assert [change(X,-3,-6,k,-2) for k in (0,1)]==[(3,3),(4,5)]
    for b in range(1,5):
        V=change(U,-1,-2,b-1,0)
        assert V==(b+4,2*b+2) and F(V)==78+12*(b-1)
    V=(5,4)
    assert [change(V,0,-1,k,0) for k in range(3)]==[(0,0),(1,2),(2,4)]
    assert [change(V,-2,-3,k,-1) for k in (0,1)]==[(2,1),(3,3)]
    assert F(change(X,-8,-8,0,-4))==168
    for j in range(1,4):
        assert F(change(X,-7,-9,j-1,-4))==189+12*(j-1)
        assert change(X,-8,-10,j-1,-4)==(j,2*j)
    print("43-point potential transitions passed")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    arithmetic()
    check_profiles()
