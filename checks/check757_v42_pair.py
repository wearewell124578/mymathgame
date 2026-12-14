"""Draft 42. Two components in the 47-point reduction."""
from check757_v42_fortythree import profiles, sizes
from check757_v42_wtwo import change,F

def g(n,m,t):
    return 35*n+24*m-129*t

def verify():
    B=(5,7)
    assert F(B)==69
    assert [change(B,0,-1,k-1,0) for k in (1,2,3)]==[(0,3),(1,5),(2,7)]
    assert [change(B,-2,-3,k-1,-1) for k in (1,2)]==[(2,4),(3,6)]
    assert change(B,-1,-2,1,-1)==(14,13)
    assert change((14,13),1,1,0,1)==(1,5)
    assert change(B,-3,-2,0,-1)==(1,5)
    assert [F(change(B,-1,-2,k-1,-1)) for k in (1,2)]==[201,213]
    assert sizes(44,39,2,5,7)=={(3,41),(10,34),(14,30),(19,25),(8,36)}
    X=(4,8)
    U=change(X,-4,-6,0,-3)
    assert U==(22,17)
    assert change(U,1,0,1,1)==B
    assert change(U,1,0,0,1)==(4,5)
    assert change(U,0,1,0,1)==(3,6)
    assert change(U,-1,-2,1,0)==(7,8)
    assert change(X,-3,-6,1,-2)==B
    assert sizes(42,37,2,7,8)=={(3,39),(10,32),(8,34),(12,30),(14,28),(17,25),(19,23),(6,36)}
    possible={(n,a,b) for group in profiles(42,37,2,7,8) for n,a,b in group if F((a,b))>=66}
    assert possible=={(39,7,8),(32,7,8),(34,5,7),(28,6,6),(17,5,4),(6,4,2)}
    assert g(43,41,19)==38 and g(42,39,18)==84 and g(43,40,19)==14
    assert g(43,39,18)==119 and g(42,37,18)==36 and g(41,38,18)==25
    print("47-point double deletion and four-end partitions passed")
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable assertions")
    verify()
