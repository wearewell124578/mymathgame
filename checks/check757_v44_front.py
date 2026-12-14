"""Draft 44. Exact arithmetic and assignment checks for Sections 2 to 4.3 and 4.4.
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
    # Integer convention throughout: omega = 6 Omega.
    r=42*w(n,m,c,t)-18*z(n,m,c,t)-9*(n-m)+48*c+5*loss
    assert r==189*n+147*m+54*c-738*t+5*loss
    return r

def star(j,b,u=1,i=0,loss=1):
    return f(-1-i,-j,b-1,-u,loss)

def e(b,loss=1):
    return f(0,-1,b-1,0,loss)

def check():
    exact=[(3,1,1,1),(10,7,1,4),(17,13,1,7)]
    assert [f(*t) for t in exact]==[30,21,12]
    assert f(14,12,1,6,-2)==26 and f(25,23,1,11,-4)==22
    assert [-star(j,2*j,0) for j in (1,2,3)]==[277,316,355]
    assert [e(b) for b in (1,2,3)]==[-142,-88,-34]
    assert [star(3,i) for i in range(1,5)]==[113,167,221,275]
    assert [star(2,i) for i in range(1,5)]==[260,314,368,422]
    assert [star(2,i,0) for i in range(1,5)]==[-478,-424,-370,-316]
    assert [star(1,i,0) for i in range(1,3)]==[-331,-277]
    assert [f(*v) for v in ((1,1,0,1,2),(2,2,0,1,3),(1,2,0,1,4),
                              (0,1,0,1,3),(1,1,0,1,1))]==[-392,-51,-235,-576,-397]
    assert -star(1,1,0,1)==520
    assert 141+star(3,6)==524<2*277
    assert 141+star(3,3)==362<370
    assert 141+star(3,1)==254<277
    assert 141+star(3,2)-287==21
    assert 141+star(3,2,i=2)<0
    assert 206+star(2,3)==574==2*287
    assert 206+star(2,2,i=1)==331<370
    assert 206+star(2,1,i=3)<0
    assert 22+star(3,2,i=1)==0
    assert 22+star(2,2)==336 and 22+star(2,1)==282
    assert 69+e(2)<0 and 69+e(3)==35<21+2*(6+5)
    assert 69+star(2,2)-21==362<370 and 69+star(2,1)==329
    for b in (1,2):
        p=star(3,b,i=1)
        q=star(2,1)+star(1,b,0)
        assert q==p+5
        if b==1:
            assert 69+q==-2
        else:
            assert 31+q==14 and 69+q==52 and 69+q-21==31
            assert 69+f(-2,-3,1,-1)==42
    assert 103+star(2,2)==417 and 103+star(2,1)==363
    assert 363+star(2,4,0)==47
    assert 103+star(2,1)+star(1,2,0)==86
    assert w(-2,-3,1,-1)==-2 and z(-2,-3,1,-1)==-1
    assert w(-2,-3,0,-1)==z(-2,-3,0,-1)==-3
    assert f(-2,-3,0,-1)==-81
    for i in (0,1):
        for j in range(i,2):
            t=[a+b+c for a,b,c in zip(exact[i],exact[j],(2,3,-1,1))]
            assert (w(*t),z(*t))==(2,1)
            assert (t[0],f(*t)) in [(8,87),(15,78),(22,69)]
    for i in (1,2):
        t=[a+c for a,c in zip(exact[i],(2,3,0,1))]
        assert (w(*t),z(*t))==(3,3)
        assert (t[0],f(*t)) in [(12,102),(19,93)]
    assert 103+f(-2,-3,0,-1,1)-25==2<6
    assert 97+e(3)==63 and 78+e(3)==44

    # Unavailable endpoints and incompatible pairs
    assert 418+star(2,3,0)==48 and 418-397==21
    assert 125+star(2,2)-21==418 and 125+star(2,1,i=2)==7
    assert [456+star(2,b,0) for b in (2,3)]==[32,86]
    assert 456+star(1,1,0)==125
    assert [144+e(b) for b in (1,2,3)]==[2,56,110]
    assert 144+star(2,1)==404 and 144+star(2,2)-21==437
    assert 144+star(2,1,i=2,loss=0)==21
    assert [467+star(2,b,0) for b in (1,2,3)]==[-11,43,97]
    assert 471+star(2,2,0,loss=0)==42 and 471+star(1,1,0)==140
    assert [499+star(2,b,0) for b in range(1,5)]==[21,75,129,183]
    assert 75+f(2,2,0,1,3)==24
    assert [206+star(2,1,i=i) for i in (0,1,2)]==[466,277,88]
    assert 206+star(2,2)-21==499
    assert 206+star(2,1)-397==69 and 201+star(2,1)-397==64
    assert 201+star(2,1,i=2,loss=0)==78
    assert w(-3,-2,0,-1)==-4
    assert 206+f(-1,0,0,0,1)==22
    assert [206+e(b) for b in (1,2,3)]==[64,118,172]
    assert 206+e(2)-21==97 and 206+e(2)-87==31
    assert 201+e(1,0)==54 and 178+e(1,0)==31
    assert 178+star(3,4,i=2)==75 and 178+star(3,2,i=2)<0

    # Leaf induction, including endpoint equalities
    assert [69+f(-4,-5,b-1,-2,2) for b in range(1,5)]==[64,118,172,226]
    assert 118+f(2,2,0,1,3)==67
    assert f(-3,-3,0,-2,2)==478
    assert 145+f(-3,-3,3,-1,2)==47<4*12
    assert 145+f(-3,-3,1,-2,2)==677<418+277
    assert f(6,3,1,2)==153
    assert 145+f(-4,-3,0,-2,2)==434
    assert f(-3,-2,0,-1)==-123 and 145+f(-3,-2,0,-1,1)==27
    assert (w(-3,-3,0,-2),z(-3,-3,0,-2))==(15,9)
    assert 69+star(3,2)-f(3,1,1,1)==206
    assert f(-7,-6,0,-3)==9 and w(-7,-6,0,-3)==z(-7,-6,0,-3)==0
    assert f(0,1,-1,0)==93 and f(-4,-4,0,-2)==132
    assert 87+21+93-132==69
    assert 69+f(-2,-3,1,-1)==42
    assert 64+f(-4,-5,0,-2,1)==54 and 64+f(-3,-3,0,-2,1)==537
    assert [145+f(-4,-5,b-1,-2,2) for b in range(1,5)]==[140,194,248,302]
    assert 248-189==59 and 302-36==266 and 194-21==173 and 194-144==50
    assert w(-1,-2,1,0)==-15
    print("PASS Draft 44 Sections 2-4.3 and 4.4 exact calculations")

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
