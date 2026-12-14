"""Erdos #757 v40, k=14. Check integer bounds in Sections 5-9.
These checks do not prove the combinatorial implications used in the text.
"""

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def change(n,m,c,t,loss=0):
    """Increments in potential. Positive loss = marks we discard."""
    w=6*n+5*m+c-24*t
    z=3*n+4*m+2*c-15*t
    p=3*n+3*m+c-13*t
    result=14*w-3*z+4*c+loss
    assert result == 75*n+58*m+12*c-291*t+loss
    assert result == 17*w-9*p+4*c+loss
    return result


def star(j,b,i=0,used=1,loss=1):
    return change(-1-i,-j,b-1,-used,loss)


def edge(b):
    return change(0,-1,b-1,0,1)


def check():
    S,L,Q=10,20,23
    h=change(3,1,1,1)
    assert h==4
    # Section 5
    A=7*17-13*3
    B=24*17-13*9
    C=11*17+13*(S-h)
    assert (A,B,C)==(80,291,265)
    assert A>4*17 and (A-17)*2+B*2-C>=17*16
    assert 2*14-3+h-S+1==20
    lo1,lo2,lo3=-star(1,2,0,0),-star(1,1,0,0),-star(2,4,0,0)
    assert (lo1,lo2,lo3)==(120,132,154)
    i1,i2=(S+change(a,0,1,0,a) for a in (1,2))
    assert (i1,i2)==(98,174) and i1<lo1
    assert i2+change(1,1,0,1,1)==17<L
    split=S+star(3,2)
    assert split==65
    assert split+2*change(2,2,0,1,3)==21<L+h
    assert split+star(2,1,2,1,0)==15<L
    assert split+star(2,1,2)==16<L
    assert S+change(3,1,1,1,3)==17
    J=S+star(3,1)
    assert J==53
    assert J+edge(1)<0 and J+edge(2)==8<S and J+edge(3)==20==L
    assert 8-9<0 and 8-4<=h
    assert J+star(2,1,2)==4<5
    # Section 6
    assert S+change(-3,-6,1,-2,2)==33
    assert 33-29==4==h
    assert S+change(-3,-6,0,-2,2)==21<Q
    assert S+change(-3,-6,0,-2,1)==L
    assert S+change(-5,-6,0,-3,3)==163
    # Section 7
    U=J+change(-3,-3,0,-2,2)
    assert U==238
    assert S+change(-4,-5,0,-2,4)==6<S
    assert S+change(-4,-5,0,-2,-3)<0
    both=U+change(-2,-1,0,0,1)+h
    assert both==S+change(-3,-6,1,-2,4)==35
    assert both-h==31 and both-29==6<S
    assert U+change(1,0,0,1,1)==Q
    assert S+change(-3,-6,0,-2,1)==L
    V=U+star(2,1,0,0)
    assert V==48
    assert V+edge(1)<0 and V+edge(2)==3<h and V+edge(3)==15<L
    assert V+star(3,2,1)==28<29
    assert V+star(3,2,1)-1-h==Q
    assert V+star(3,1,1)==16<L
    assert U+star(1,1,0,0)==106
    # Sections 8-9
    assert J+star(3,2,1)-h==29
    assert S+change(-8,-8,0,-4)==110<lo1
    T=[S+change(-7,-9,b-1,-4) for b in (1,2,3)]
    assert T==[127,139,151]
    assert max(T)<lo3
    assert T[0]-lo1==T[1]-lo2==7<2*h
    assert T[0]-lo2<0
    assert 7-3<=h and 7-6-1<=0
    assert change(-3,-6,0,-2,1)==10==S
    assert change(-3,-6,0,-2,-9)==0
    print("PASS Sections 5-9, k=14; structure",S,"leaf",L,Q,
          "J",J,"U",U,"V",V,"windows",T)


if __name__=="__main__":
    check()
