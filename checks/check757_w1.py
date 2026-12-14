"""Erdos #757. W=1, F<10: local checks and strict budgets.
Put this file beside check757_v14.py and its dependencies.
"""
from collections import Counter
from itertools import combinations
from check757_v14 import atoms

if not __debug__:
    raise RuntimeError("Run without -O")


def covers(edges, vertices, size):
    return [s for s in map(set, combinations(vertices, size))
            if all(s.intersection(f) for f in edges)]


def local_roots():
    found = []
    for name, edges, ports in atoms:
        d = Counter(sum(edges, ()))
        for e in edges:
            if any(d[a]!=2 for a in e):
                continue
            for v in d:
                if d[v]!=1 or any(v in f and set(e).intersection(f) for f in edges):
                    continue
                base = [f for f in edges if f!=e]
                found.append((name,e,v))
                assert {v,0,7 if name=='U' else 9} in covers(base,d,3)
    assert found == [('U',(6,8,9),3), ('L',(3,4,5),8)]
    print("W1: both leaf roots admit a three-point cover after deletion PASS")


def two_leaves():
    edges = ['atb','acd','aef','bce','dfk']
    vertices = 'atbcdefk'
    assert not covers(edges,vertices,2)
    best = covers(edges,vertices,3)
    assert len(best)==14
    for s,missing in [('t','abk'),('k','tdf')]:
        assert {v for v in vertices if not any({s,v}<=C for C in best)}==set(missing)
    print("W1: eight-point leaf exception PASS")


def arithmetic():
    def f(n,m,c,t,loss=0):
        return 99*n+78*m+12*c-387*t+loss
    def star(j,b,i=0,used=1):
        return f(-1-i,-j,b-1,-used,1)
    X=10
    assert X+f(2,0,1,0,2)==222<239
    assert 222-208==14<18
    split=X+star(3,2)
    assert split==77<78
    assert split-60==17<18 and split-63==14<18
    assert split+star(2,1,2)==12<18
    J=X+star(3,1)
    assert J==65
    assert J+f(0,-1,1,0,1)==0
    assert J+f(0,-1,2,0,1)==12<18
    assert J+star(2,1,2)==0
    assert J+star(3,6)==180<328
    assert J+star(3,3)==144<164
    assert J+star(3,2,2)<0
    assert X+f(-3,-6,1,-2,2)==33
    assert X+f(-5,-6,0,-3,3)==211<239
    U=J+f(-3,-3,0,-2,2)
    assert U==310 and 18*19-3*11==309
    assert U+12==322<328 and U-99==211<239
    assert U+star(1,1,1,0)==35 and 18*2-3==33
    for b in range(1,5):
        assert 309+star(2,b,used=0)-1==18*(b+2)-6*(b-1)==54+12*(b-1)
    assert 54+f(0,-1,1,0,1)<0
    assert 54+f(0,-1,2,0,1)<2
    assert J+star(3,2,1)==33
    assert X+f(-8,-8,0,-4)==142<164
    assert [X+f(-7,-9,b-1,-4) for b in (1,2,3)]==[163,175,187]
    assert 163<164 and 175<176 and 187<218
    print("W1: arithmetic PASS")


if __name__ == "__main__":
    local_roots()
    two_leaves()
    arithmetic()
