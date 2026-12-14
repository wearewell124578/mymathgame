"""Draft 43. Exact arithmetic and assignment checks for Sections 2 to 4.3 and 4.4.
These finite checks do not establish the induction.
"""
from itertools import combinations, product
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")

def w(n,m,c,t):
    return 6*n+5*m+c-24*t

def z(n,m,c,t):
    return 3*n+4*m+2*c-15*t

def f(n,m,c,t,loss=0):
    r=8*w(n,m,c,t)-3*z(n,m,c,t)-(n-m)+7*c+loss
    assert r==38*n+29*m+9*c-147*t+loss
    return r

def star(j,b,u=1,i=0,loss=1):
    return f(-1-i,-j,b-1,-u,loss)

def e(b,loss=1):
    return f(0,-1,b-1,0,loss)

def check():
    exact=[(3,1,1,1),(10,7,1,4),(17,13,1,7)]
    assert [f(*t) for t in exact]==[5,4,3]
    assert f(14,12,1,6,-2)==5
    assert f(25,23,1,11,-4)==5
    assert [-star(j,2*j,0) for j in (1,2,3)]==[57,68,79]
    assert [e(b) for b in (1,2,3)]==[-28,-19,-10]
    assert [star(3,i) for i in range(1,5)]==[23,32,41,50]
    assert [star(2,i) for i in range(1,5)]==[52,61,70,79]
    assert [star(2,i,0) for i in range(1,5)]==[-95,-86,-77,-68]
    assert [star(1,i,0) for i in range(1,3)]==[-66,-57]
    assert [f(*v) for v in ((1,1,0,1,2),(2,2,0,1,3),(1,2,0,1,4),
                              (0,1,0,1,3),(1,1,0,1,1))]==[-78,-10,-47,-115,-79]
    assert -star(1,1,0,1)==104
    assert 30+star(3,6)==98<2*57
    assert 30+star(3,3)==71<77
    assert 30+star(3,1)==53<57
    assert 30+star(3,2)-59==3
    assert 30+star(3,2,i=2)<0
    assert 42+star(2,3)==112<2*57
    assert 42+star(2,2,i=1)==65<77
    assert 42+star(2,1,i=3)<0
    assert 5+star(3,2,i=1)<0
    assert 5+star(2,2)==66 and 5+star(2,1)==57
    assert 15+e(2)<0 and 15+e(3)-2<4
    assert 15+star(2,2)<77 and 15+star(2,1)<68
    for b in (1,2):
        p=star(3,b,i=1)
        q=star(2,1)+star(1,b,0)
        assert q==p+1
        if b==1:
            assert 15+q==1 and 15+q-5<=0
        else:
            assert 6+q==1 and 15+q==10 and 15+q-4==6
            assert 15+f(-2,-3,1,-1)==8
    assert 22+star(2,2)==83 and 22+star(2,1)==74
    assert 74+star(2,4,0)==6
    assert 22+star(2,1)+star(1,2,0)==17
    assert w(-2,-3,1,-1)==-2 and z(-2,-3,1,-1)==-1
    assert w(-2,-3,0,-1)==z(-2,-3,0,-1)==-3
    assert f(-2,-3,0,-1)==-16
    for i in (0,1):
        for j in range(i,2):
            t=[a+b+c for a,b,c in zip(exact[i],exact[j],(2,3,-1,1))]
            assert (w(*t),z(*t))==(2,1)
            assert (t[0],f(*t)) in [(8,17),(15,16),(22,15)]
    for i in (1,2):
        t=[a+c for a,c in zip(exact[i],(2,3,0,1))]
        assert (w(*t),z(*t))==(3,3)
        assert (t[0],f(*t)) in [(12,20),(19,19)]
    assert 22+f(-2,-3,0,-1,1)-5==2
    assert 16+e(3)-2==4

    # Unavailable endpoints and incompatible pairs
    assert 83+star(2,3,0)==6 and 83-79==4
    assert 22+star(2,2)==83 and 22+star(2,1,i=2)<0
    assert [88+star(2,b,0) for b in (2,3)]==[2,11]
    assert 88+star(1,1,0)==22
    assert [29+e(b) for b in (1,2,3)]==[1,10,19]
    assert 29+star(2,1)==81 and 29+star(2,2)-4==86
    assert 29+star(2,1,i=2,loss=0)==4
    assert [95+star(2,b,0) for b in (1,2,3,4)]==[0,9,18,27]
    assert 95+star(2,2,0,loss=0)==8 and 95+star(1,1,0)==29
    assert [99+star(2,b,0) for b in (1,2,3,4)]==[4,13,22,31]
    assert 13+f(2,2,0,1,3)==3
    assert [42+star(2,1,i=i) for i in (0,1,2)]==[94,56,18]
    assert 42+star(2,2)-4==99
    assert 42+star(2,1)-79==15
    assert 41+star(2,1,i=2,loss=0)==16
    assert w(-3,-2,0,-1)==-4
    assert 42+f(-1,0,0,0,1)==5
    assert [42+e(b) for b in (1,2,3)]==[14,23,32]
    assert 42+e(3)-2==30 and 42+e(2)-17==6
    assert 41+e(1,0)==12 and 34+e(1,0)==5
    assert 34+star(3,4,i=2)==8 and 34+star(3,2,i=2)<0

    # Leaf induction
    assert [110+star(2,b,0) for b in range(1,5)]==[15,24,33,42]
    assert 24+f(2,2,0,1,3)==14
    assert f(-3,-3,0,-2,2)==95
    assert 30+f(-3,-3,3,-1,2)==5
    assert 30+f(-3,-3,3,-1,1)-4==0
    assert 30+f(-3,-3,1,-2,2)==134<83+57
    assert f(6,3,1,2)==30
    assert 30+f(-4,-3,0,-2,2)==87
    assert w(-3,-2,0,-1)==-4 and f(-3,-2,0,-1)==-25
    assert 30+f(-3,-2,0,-1,1)==6
    assert (w(-3,-3,0,-2),z(-3,-3,0,-2))==(15,9)
    assert 15+star(3,2)-f(3,1,1,1)==42
    assert f(-7,-6,0,-3)==1 and w(-7,-6,0,-3)==z(-7,-6,0,-3)==0
    assert f(0,1,-1,0)==20 and f(-4,-4,0,-2)==26
    assert 17+4+20-26-1==14
    assert 15+f(-2,-3,1,-1)==8
    assert 14+f(-4,-5,0,-2,1)==12 and 13+f(-3,-3,0,-2,1)==107

    # Wide thresholds and newly gained marks
    assert [30+f(-4,-5,b-1,-2,2) for b in range(1,5)]==[29,38,47,56]
    assert 47-38==9 and 47-41==6 and 38-4==34 and 38-29==9
    assert w(-1,-2,1,0)==-15
    for vals in product(range(10),repeat=3):
        assert sum(max(v,3) for v in vals)>=9
    print("PASS Sections 2-4.3 and 4.4 exact arithmetic")

def restore_three():
    # After deleting the vertex of degree three, or a vertex of degree
    # two followed by a leaf, each task can use the blocks it touches.
    # With a strong block, give it two tasks; the other takes one.
    choices=((0,),(1,),(0,1))
    count=0
    for bins in product(choices,repeat=3):
        if any(sum(j in p for p in bins)<2 for j in (0,1)):continue
        for strong in (0,1):
            assert any(out.count(strong)==2 for out in product(*bins))
            count+=1
    print("PASS three tasks on two blocks",count)

def restore_two():
    # Index 4 is the designated point. Treat positions as distinct,
    # making the task harder. Each whole pair is internally nonadjacent.
    pairs=((0,1),(2,3))
    ntests=0
    for b in (2,3,4):
        for bins in product(range(b),repeat=4):
            if set(bins)!=set(range(b)):continue
            group=bins+(0,)
            edges=[ij for ij in combinations(range(5),2) if group[ij[0]]==group[ij[1]]]
            for mask in range(1<<len(edges)):
                bad={e for i,e in enumerate(edges) if (mask>>i)&1}
                def ok(i,j):
                    return tuple(sorted((i,j))) not in bad
                def allowed(S):
                    return len(S)<=2 and all(ok(i,j) for i,j in combinations(S,2))
                if any(all(allowed([i for i in (x,y,4) if group[i]==j]) for j in range(b))
                       for x,y in product(*pairs)):
                    continue
                ntests+=1
                if b==4:raise AssertionError((b,bins,bad))
                if b==3:
                    assert any(all(group[i]==0 and not ok(i,4) for i in p) for p in pairs)
                    continue
                if any(group[p[0]]==group[p[1]]==group[q] and
                       not any(ok(i,q) for i in p) for p in pairs for q in range(5)):
                    continue
                assert all(group[p[0]]!=group[p[1]] for p in pairs)
                assert all(not ok(i,4) for i in range(4) if group[i]==0)
                assert all(not ok(i,j) for i,j in combinations(range(4),2)
                           if group[i]==group[j]==1)
    print("PASS two tasks with a designated point",ntests)

if __name__=="__main__":
    check()
    restore_three()
    restore_two()
