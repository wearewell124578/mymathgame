"""Erdos 757, draft 42, Sections 5 to 9.
Finite arithmetic, assignment and incidence checks, not the general induction.
Uses only the Python standard library.
"""
from itertools import combinations, combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Run without -O")

def f(n,m,c,t,loss=0):
    W=6*n+5*m+c-24*t
    Z=3*n+4*m+2*c-15*t
    P=3*n+3*m+c-13*t
    val=9*W-3*Z+6*c+loss
    assert val==45*n+33*m+9*c-171*t+loss==12*W-9*P+6*c+loss
    return val

def star(j,b=1,i=0,hit=1,loss=1):
    return f(-1-i,-j,b-1,-hit,loss)

def edge(b):
    return f(0,-1,b-1,0,1)

def numerics():
    # 5.1,5.2
    S=8
    assert (7*60,24*60-45*13,11*60+5*13,60+13)==(420,855,725,73)
    assert 420>4*73 and 420*2+855*2-725>=25*73
    assert 2*12-9+6-S+1==14
    assert 14*5==70
    assert [S+f(i,0,1,0,i) for i in (1,2)]==[63,109]
    assert 109+f(1,1,0,1,1)==17
    split=S+star(3,2)
    assert split==45
    assert split+2*f(2,2,0,1,3)==21 and 21-6<=18
    assert split-6==39 and 39+star(2,1,2,1,0)==9
    assert S+f(3,1,1,1,3)==17
    # 5.3
    J=S+star(3)
    assert J==36 and [J+edge(i) for i in range(1,4)]==[4,13,22]
    assert 22-18<6 and 22-6<=18
    assert 13-6-1==6
    assert J+star(2,2,2)==16
    assert J+star(2,1,2)==7
    assert 7-5-2==7-6-1==0
    # 6
    assert S+f(-3,-6,1,-2,2)==28
    assert 28-6+edge(3)==8 and 8-6<6 and 8-9<0
    assert S+f(-3,-6,0,-2,2)==19 and 19+edge(3)==5
    assert S+f(-3,-6,0,-2,1)==18
    assert S+f(-5,-6,0,-3,3)==101
    # 7
    U=J+f(-3,-3,0,-2,2)
    assert U==146
    assert S+f(-4,-5,0,-2,3)==8
    assert S+f(-3,-6,1,-2,4)==30
    assert U+f(-2,-1,0,0,1)+6==30
    assert 30-6+edge(3)==10 and 10-6<6
    for k,delta in [(5,0),(5,1),(6,1)]:
        for j in range(1,11):
            lost=0 if j==1 and k==5 else delta
            assert 29+f(-2,-3,0,-1,lost-k-j)<=5
    assert U+f(1,0,0,1,1)==21
    assert S+f(-3,-6,0,-2,1)==18
    V=J+f(-4,-5,0,-2,2)
    assert V==35
    assert [V+edge(i) for i in range(1,4)]==[3,12,21]
    assert V+star(2,1,2)==6
    assert [V+star(3,i,1) for i in (1,2)]==[18,27]
    assert U+star(1,2,0,0)==78 and U+star(1,1,0,0)==69
    # 8
    assert J+star(3,2,1)-6==22
    assert V+star(3,4,2)==0
    assert V+star(2,2,2)==15
    assert S+f(-4,-5,0,-2,-5)==0
    assert S+f(-8,-8,0,-4)==68
    T=[S+f(-7,-9,b-1,-4) for b in (1,2,3)]
    assert T==[80,89,98] and T[-1]-45<68
    assert [T[0]+star(2,b,0,0) for b in range(1,5)]==[-30,-21,-12,-3]
    assert [T[0]+star(1,b,0,0) for b in range(1,4)]==[3,12,21]
    assert 12-5-1==6
    # 9
    assert -3+f(-3,-6,0,-2,1)==7
    assert f(-3,-6,0,-2,-9)==0
    print("k=9 h=6 integer estimates PASS",J,U,V,T)

def alloc(a,b):
    for S in combinations(range(4),2):
        T=set(range(4))-set(S)
        if (all(a[j] for j in S) and all(b[j] for j in T)
            and any(b[j]>=2 for j in T)):
            return True
    return False

def assignments():
    failures=[]
    count=0
    for r in (1,2):
        for q in combinations_with_replacement(range(3),3):
            a=(r,)+q
            if 3<=sum(a)<=6:
                count+=1
                b=tuple(n-x for n,x in zip((3,2,2,2),a))
                if not alloc(a,b):
                    failures.append(a)
    assert failures==[(2,1,1,1),(2,1,1,2)]
    print("Section 5.3", count, "patterns, residuals", failures)
    failures=[]
    count=0
    for r in (1,2):
        for q in combinations_with_replacement(range(3),2):
            for j in range(3):
                a=(r,)+q+(j,)
                if sum(a)<=5:
                    count+=1
                    b=tuple(n-x for n,x in zip((3,2,2,3),a))
                    if not alloc(a,b):
                        failures.append(a)
    assert failures==[(1,0,0,0),(2,0,0,0)]
    print("Section 7.3",count,"patterns, residuals",failures)

def check_cross():
    """Test the minimal named edges in the last two-cross case of 7.3.
    Unknown internal edges of the two blocks are dealt with in the proof.
    """
    count=0
    for D,F in [(True,False),(False,True),(True,True)]:
        for h in ("H" if D else "ce"):
            for j in ("J" if F else "dfg"):
                d="ik" if D else ''.join(x for x in 'bce' if x!=h)
                u="ln" if F else ''.join(x for x in 'dfg' if x!=j)
                for y in (u,u[::-1]):
                    edges=['bce','dfg','tab','acd','aef',
                           'z'+d[0]+y[0],'z'+d[1]+y[1]]
                    if D:edges.append(h+d)
                    if F:edges.append(j+u)
                    edges=list(map(frozenset,edges))
                    e=frozenset('t'+h+j)
                    assert len(e)==3 and all(len(g&e)<=1 for g in edges)
                    for S in combinations(edges,4):
                        pts=frozenset.union(*S,e)
                        if len(pts)==7:
                            # A linear five-edge, seven-point graph of
                            # minimum degree two is the forbidden F7.
                            assert min(sum(v in g for g in S+(e,))
                                       for v in pts)<2
                    for size in range(1,len(edges)+1):
                        for S in combinations(edges,size):
                            pts=frozenset.union(*S)
                            if e<=pts:
                                assert len(pts)-len(S)>=3
                    count+=1
    assert count==12
    print("Section 7.3",count,"named two-cross cores PASS")

if __name__=="__main__":
    numerics()
    assignments()
    check_cross()
