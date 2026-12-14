"""Finite calculations in v38_signal. Not a structural proof."""
from itertools import combinations
from check757_v38_ports import edges,walk,profile
if not __debug__:raise RuntimeError("run without -O")

def checkexample():
    A=[0,10,100,1000,10000,100000,5,55,550,5500,55000]
    E=edges(A)
    assert len(E)==5
    for a,b,c,d in combinations(sorted(A),4):
        assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
    H=walk(A,E)
    assert H[1](H[2])==3
    assert profile(H,(2,5,0,1))[:4]==(0,0,0,1)
    hits,opt,full=H
    rem=full&~(hits[2]|hits[5])
    assert opt(rem)==2 and not rem&~(hits[1]|hits[4])
    assert not (full&~hits[2])&~(hits[1]|hits[4])
    assert (full&~(hits[1]|hits[4]))!=0

def charge(n,d,t):
    return (n,d,59*n-24*d-129*t)

def remove(x,j,usable=True):
    n,d,g=x
    return n-1,d+j-1,g-35-24*j+129*usable
def restore(x):
    n,d,g=x
    return n+1,d,g-70
def dropisolates(x,k):
    n,d,g=x
    return n-k,d-k,g-35*k

def low():
    rows=[]
    for n in range(3,53):
        for d in range(2,n):
            for t in range(1,n-d+1):
                _,_,g=charge(n,d,t)
                if 2*(d-2)<=g<=5:rows.append((n,d,g))
    assert rows==[(3,2,0),(10,3,2),(14,2,4),(17,4,4),(38,2,1),(45,3,3),(49,2,5),(52,4,5)],rows
    for n,d in [(45,3),(52,4)]:
        t=(59*n-24*d)//129
        g=charge(n,d,t)[2]
        assert 3*g-6*(d-2)==3 and 7*n-4*d+2-15*t==5
    assert remove((45,3,3),4)==(44,6,1)
    assert remove((52,4,5),4)==(51,7,3)
    for n,d in [(48,5),(51,7)]:
        assert not any((3*i+10*j,2*i+3*j,2*j)==(n,d,3) for i in range(4) for j in range(2))
    assert [(r,s) for r in rows for s in rows if r[0]<s[0] and tuple(a+b for a,b in zip(r,s))==(52,4,5)]==[
        ((3,2,0),(49,2,5)),((14,2,4),(38,2,1))]
    assert charge(49,2,22)==(49,2,5) and 4*48-9*21==3

def triples():
    for X,end,other in [((49,4,86),(48,5,3),(45,3,3)),((42,3,84),(41,4,1),(38,2,1))]:
        assert remove(X,2,False)==end
        K=remove(X,1,False)
        assert K[2]<=27
        C=remove(K,2)
        assert C[2]<83 and restore(C)==end and dropisolates(C,2)==other
    for n,d,t,j,g in ((52,2,23,3,53),(52,3,23,2,29),(45,2,20,2,27)):
        x=charge(n,d,t)
        assert x[2]==g
        y=remove(x,j)
        assert y[2] in (73,75)
        assert restore(y) in ((52,4,5),(45,3,3))
    for D,maxsize in ((0,45),(1,52)):
        r=[]
        for n in range(3,maxsize+1):
            if (4*n-D)%9:continue
            for d in range(2,n):
                x=charge(n,d,(4*n-D)//9)
                if x[2]>23:r.append(x)
        assert r==([(45,2,27)] if D==0 else [(43,2,38),(52,2,53),(52,3,29)]),r
    assert 38+129-70-4*24==1

def five():
    for n,d,g in [(50,3,40),(43,2,38),(41,2,49),(50,2,64)]:
        t=(59*n-24*d-g)//129
        assert charge(n,d,t)==(n,d,g)
        assert charge(n+2,d,t+1)==(n+2,d,g-11)
        assert 3*d<10 and g-2-35<35 and g+94-24*5<46
        j=2 if g<=40 else 3
        x=remove((n,d,g),j)
        assert x[2]<83 or x in [(49,4,86),(42,3,84)]
        for k in range(1,n):
            G=g-2*k
            if G<46:continue
            if G>=59:
                assert (n-k-1,d+3*k,G-59) in [(48,5,3),(47,8,1)]
            for r in range(4,d+3*k+1):
                if 3*(G-46)-6*(r-3)<21:continue
                assert n==50 and d==2 and 3*r<20
                assert k>=2 and G-59<=1 or k==1 and d+3*k-r<=1
    for leave in range(5):
        pts=set(range(5))-{leave}
        assert any(all(i//2!=j//2 for i in pair for j in pts-set(pair)) for pair in combinations(pts,2))

if __name__=='__main__':
    checkexample();low();triples();five()
    print('Double-deletion example, component gaps, degree thresholds, all five choices PASS')
