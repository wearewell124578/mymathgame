"""Draft 43 optional appendix. Integer bounds and residual contact matrices."""
from itertools import product
from collections import Counter

if not __debug__:
    raise RuntimeError("Use Python without -O")

def t(n,m,c,h):
    return 39*n+28*m+2*c-147*h

def change(n,m,c,h,loss=0):
    return t(n,m,c,h)-n+m+7*c+loss

def edge(b):
    return change(0,-1,b-1,0,1)

def star(j,b=1,i=0,hit=1):
    return change(-1-i,-j,b-1,-hit,1)

def check():
    assert 1+t(-4,-6,1,-3)==120 and 1+t(-4,-5,0,-2)==-1
    assert 1+t(-15,-17,1,-7)==-29 and 1+t(-15,-18,0,-8)==88
    assert 88+2<2*65 and 88-39<65 and 88+7-5<95
    H=change(-3,-6,0,-2,1)
    assert H==7 and H+star(3,2)==39
    assert H+change(3,1,1,1)==12 and H+change(3,1,1,1,3)==15
    D=H+star(3,2)-5
    assert D==34 and [D+edge(b) for b in (1,2,3)]==[6,15,24]
    assert [D+star(2,b) for b in (1,2,4)]==[86,95,113]
    assert change(1,1,0,1,1)==-79
    assert D+star(3,4,2)==8 and D+star(3,2,2)<0
    assert D+star(2,2,2)==19 and D+star(2,1,2)==10
    U=D+change(-3,-3,0,-2,3)
    assert U==130 and U+9-57==82
    assert U+star(2,3,0,0)==53 and U+star(2,2,1,0)==6
    assert U+star(2,1,0,0)==35
    assert H+change(-9,-8,1,-4,1)==31 and 31-3 < 29
    J=H+star(3)
    assert J==30 and [J+edge(b) for b in (1,2,3)]==[2,11,20]
    assert [H+change(-3,-6,b-1,-2,1) for b in (1,2)]==[14,23]
    assert 14+change(-3,-3,0,-2)==107
    assert [14+change(-4,-5,0,-2,ell) for ell in (2,0)]==[13,11]
    assert 14+star(3,2)-5==41
    assert 41+edge(3)==31<29+2*3
    assert 41+star(2)+change(1,1,0,1,1)==14
    assert 41+star(2)-1+change(1,1,0,1,1)==13
    print("Threshold and component calculations PASS")

def matrices():
    sides = ((0,1), (2,3))
    choices = list(product(*sides))
    rows = ((), (0,), (1,), (2,), (3,)) + sides
    counts = Counter()
    shapes = Counter()
    total = 0
    for mat in product(rows, repeat=4):
        contacts = [(i,j) for i,row in enumerate(mat) for j in row]
        if any(len({i//2 for i,j in contacts if j==x})>1 for x in range(4)):
            continue
        total += 1
        jointly = [(A,B) for A,B in product(choices,repeat=2)
                   if not any(i in A and j in B for i,j in contacts)]
        if not jointly:
            if any(all((i,j) in contacts for i,j in product(I,J))
                   for I,J in product(sides,repeat=2)):
                continue
            shapes[len(contacts)] += 1
            for pairs in (contacts, [(b,a) for a,b in contacts]):
                for w in {a for a,b in pairs}:
                    assert any(all(any((u,v) in pairs for v in Q)
                                   for u in (w,w^1)) for Q in choices)
            continue
        touched=[sum(i in A or j in B for i,j in contacts) for A,B in jointly]
        assert not contacts or max(touched)>0
        if max(touched)>1:
            continue
        counts[len(contacts)] += 1
        if len(contacts)==2:
            (a,b),(c,d)=contacts
            assert (a==c and b//2==d//2) or (b==d and a//2==c//2)
    assert total==743 and counts=={0:1,1:16,2:16}
    assert shapes=={4:8,5:16}
    print("Double contact with both members of a side PASS", dict(shapes))
    print(total, "side-respecting contact matrices,", dict(counts), "survive")

if __name__ == '__main__':
    check()
    matrices()
