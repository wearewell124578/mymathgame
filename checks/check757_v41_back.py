"""Erdos #757 v41. Integer estimates and the assignment in Sections 5 to 9.
Checks local calculations only. Does not prove the general theorem.
"""
from itertools import product, combinations

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def assignment():
    # A is a strong block, B the other block.  Each whole pair assigned
    # to B is internally nonadjacent, also for the two B-positions on e.
    count = 0
    for r in (1,2):
        for a in product(range(3), repeat=3):
            positions = (r,)+a
            if not 3 <= sum(positions) <= 4:
                continue
            b = tuple(n-x for n,x in zip((3,2,2,2), positions))
            valid = False
            for tasks in combinations(range(4),2):
                other = set(range(4))-set(tasks)
                if (all(positions[j] for j in tasks)
                    and all(b[j] for j in other)
                    and any(b[j]>=2 for j in other)):
                    valid = True
            assert valid, positions
            count += 1
    print("5.3: allocations checked",count)


def check(k):
    assert k in (13,12)
    def choose(a,b):
        return a if k==13 else b
    A,B,C=choose((69,53,267),(63,48,243))
    h=18-k
    S,L,Q=choose((10,20,23),(8,18,21))
    lo=choose(28,27)
    def f(n,m,c,t,loss=0):
        w=6*n+5*m+c-24*t
        z=3*n+4*m+2*c-15*t
        p=3*n+3*m+c-13*t
        value=k*w-3*z+h*c+loss
        assert value==A*n+B*m+12*c-C*t+loss
        assert value==(k+3)*w-9*p+h*c+loss
        return value
    def star(j,b,i=0,used=1,loss=1):
        return f(-1-i,-j,b-1,-used,loss)
    def edge(b):
        return f(0,-1,b-1,0,1)

    # 4.3.2
    tri=L-1+f(-3,-3,0,-2,1)
    vz=L-1+f(-4,-5,0,-2,1)
    assert tri==choose(188,171) and vz==choose(13,12)
    assert f(9,6,1,3,-9)>vz
    rest=tri+f(-8,-10,0,-4,5)
    assert rest==choose(179,164)
    assert rest+f(-2,-1,0,0,1)<0 and rest+f(0,1,0,1,3)<0

    # Sections 5, 6
    den=k+3
    assert (7*den-39,24*den-117,11*den+13*(S-h))==choose(
        (73,267,241),(66,243,191))
    assert 7*den-39>4*den
    assert 2*k-3+h-S+1==choose(19,20)
    lo1,lo2,lo3=-star(1,2,0,0),-star(1,1,0,0),-star(2,4,0,0)
    assert (lo1,lo2,lo3)==choose((109,121,138),(98,110,122))
    i1,i2=(S+f(a,0,1,0,a) for a in (1,2))
    assert (i1,i2)==choose((92,162),(84,148)) and i1<lo1
    assert i2+f(1,1,0,1,1)==choose(18,17)<=L
    split=S+star(3,2)
    assert split==choose(62,57)
    assert split+2*f(2,2,0,1,3)==choose(22,21)<L+h
    assert split+star(2,1,2,1,0)==choose(16,15)<L
    assert split+star(2,1,2)==choose(17,16)<L
    assert S+f(3,1,1,1,3)==choose(18,17)
    J=S+star(3,1)
    assert J==choose(50,45)
    assert J+edge(1)<0 and J+edge(2)==10 and J+edge(3)==22
    assert 22-L<h and 22-6<L
    assert 10-S<h and 10-3<S
    assert 10-9-2<0 and 10-5<=h
    assert J+star(2,1,2)==choose(5,4)<=5
    assert S+f(-3,-6,1,-2,2)==choose(33,31)<=lo+h
    assert S+f(-3,-6,0,-2,2)==choose(21,19)<Q
    assert S+f(-3,-6,0,-2,1)==L
    assert S+f(-5,-6,0,-3,3)==choose(151,137)
    # Section 7
    U=J+f(-3,-3,0,-2,2)
    assert U==choose(220,200)
    assert S+f(-4,-5,0,-2,4)==choose(7,6)<S
    assert S+f(-4,-5,0,-2,-3)<=0
    both=U+f(-2,-1,0,0,1)+h
    assert both==S+f(-3,-6,1,-2,4)==choose(35,33)
    assert both-h==choose(30,27) and both-lo<S
    assert U+f(1,0,0,1,1)==Q
    V=U+star(2,1,0,0,choose(1,0))
    assert V==choose(46,41)
    assert V+edge(1)<0 and V+edge(2)==6 and V+edge(3)==18<=L
    assert V+star(3,2,1)==choose(29,27)
    assert V+star(3,2,1)-1-h==choose(23,20)<=Q
    assert V+star(3,1,1)==choose(17,15)<L
    assert V+star(2,1,2)==choose(1,0)
    assert U+star(1,1,0,0)==choose(99,90)
    # Sections 8-9
    assert J+star(3,2,1)-h==choose(28,25)<=lo
    assert S+f(-8,-8,0,-4)==choose(102,92)<lo1
    T=[S+f(-7,-9,b-1,-4) for b in (1,2,3)]
    assert T==choose([118,130,142],[107,119,131])
    assert T[2]-lo3==choose(4,9)<2*h
    assert T[2]-lo3-3<=h and T[1]<lo3
    assert T[0]-lo1==T[1]-lo2==9<2*h
    assert T[0]-lo2<0 and 9-5<h
    if k==12:
        assert 9-3<=h<S
    assert choose(-1,-3)+f(-3,-6,0,-2,1)<S
    assert f(-3,-6,0,-2,-9)==0
    print("PASS Sections 4.3.2, 5-9, k =",k,"J",J,"U",U,"V",V,
          "windows",T)


if __name__=="__main__":
    assignment()
    for k in (13,12):
        check(k)
