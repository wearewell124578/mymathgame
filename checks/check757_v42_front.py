"""Draft 42. Exact arithmetic and assignment checks for Sections 2 to 4.3 and 4.4.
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
    r=9*w(n,m,c,t)-3*z(n,m,c,t)+6*c+loss
    assert r==45*n+33*m+9*c-171*t+loss
    return r

def star(j,b,u=1,i=0,loss=1):
    return f(-1-i,-j,b-1,-u,loss)

def e(b,loss=1):
    return f(0,-1,b-1,0,loss)

def check():
    # Sections 2 and 3.1
    assert f(3,1,1,1)==6
    assert 9*1-3*2+6-2==7
    assert [-star(j,2*j,0) for j in (1,2,3)]==[68,83,98]
    assert [e(b) for b in (1,2,3)]==[-32,-23,-14]
    assert [star(3,i) for i in range(1,5)]==[28,37,46,55]
    assert [star(2,i) for i in range(1,5)]==[61,70,79,88]
    assert [star(2,i,0) for i in range(1,5)]==[-110,-101,-92,-83]
    assert [star(1,i,0) for i in range(1,3)]==[-77,-68]
    assert [f(*v) for v in ((1,1,0,1,2),(2,2,0,1,3),(1,2,0,1,4),
                              (0,1,0,1,3),(1,1,0,1,1))]==[-91,-12,-56,-135,-92]
    assert -star(1,1,0,1)==122
    assert 36+star(3,6)==109<2*68
    assert 36+star(3,3)==82<83
    assert 36+star(3,1)==64<68
    assert 36+star(3,2)-68==5<6
    assert 36+star(3,2,i=2)<0
    assert 52+star(2,3)==131<136
    assert 52+star(2,2,i=1)==77<83
    assert 52+star(2,1,i=3)<0
    assert 7+star(3,2,i=1)<0
    assert 7+star(2,2)==77 and 7+star(2,1)==68
    assert 21+e(2)<0 and 21+e(3)-2<6
    assert 21+star(2,2)<92 and 21+star(2,1)<83
    for b in (1,2):
        p=star(3,b,i=1)
        q=star(2,1)+star(1,b,0)
        assert q==p+1
        if b==1:
            assert 21+q==5<6 and 21+q-5<=0
        else:
            assert 9+q==2<7 and 21+q==14
            assert 21+q-6==8<9
            assert 21+f(-2,-3,1,-1)==12 and w(-2,-3,1,-1)==-2

    assert 24+star(2,2)==94<98 and 24+star(2,1)==85
    assert 85+star(2,4,0)==2
    assert 24+star(2,1)+star(1,2,0)==17
    assert w(-2,-3,1,-1)==-2 and z(-2,-3,1,-1)==-1
    assert 24+f(-2,-3,0,-1,2)==8
    assert 23+f(-2,-3,0,-1,1)-5==1
    assert 6-f(-2,-3,0,-1)==24

    # Sections 3.2 and 3.3
    assert 98+star(2,2,0)<0 and 98+star(2,3,0)==6
    assert 28+star(2,1,i=2)<0 and 28+star(2,2)==98
    assert 28+e(2)==5 and 28+e(3)==14<21
    U=105
    assert U+star(2,1,0)<0 and U+star(2,2,0)==4 and U+star(2,3,0)==13
    assert U+star(1,1,0)==28
    for lim in (36,37,38,49,50):
        base=28 if lim<49 else 36
        use=105 if lim<49 else 114
        assert lim+e(3)<=base
        assert lim+e(2)-21<=6
        assert lim+star(2,1,i=1)<=68 and lim+star(2,1,i=2)<=21
        assert lim+star(2,2)-use<=6 and lim+star(2,1)<=use
        if lim<=37:
            assert lim+star(2,1)<=98
        if lim in (37,38):
            assert lim+star(3,3,i=2)<0 and lim+star(3,4,i=2)<68
    assert 36+e(1,0)-3==0 and 37+e(1)<6 and 38+e(1)==6
    assert star(2,1,i=2,loss=0)==-30 and w(-3,-2,0,-1)==-4
    U=114
    assert [U+star(2,b,0) for b in range(1,5)]==[4,13,22,31]
    assert U+star(2,1,0)-4==0 and U+star(2,2,0,loss=0)==12
    assert U+star(2,3,0)-2<=21
    assert U+star(1,1,0)==37 and U+star(1,1,0,loss=0)==36
    assert 50+f(-1,0,0,0,1)==6
    assert 38+star(2,1)-92==7
    assert 49+star(2,1)-92==18 and 50+e(1)==18 and 49+e(1)-1==16

    # Section 4
    J=8+star(3,1)
    arms=f(-3,-3,0,-2,2)
    lo=19+arms
    hi=J+arms
    assert (J,arms,lo,hi)==(36,110,129,146)
    assert lo-122==7 and lo-135<0
    assert [lo+star(2,b,0) for b in range(1,5)]==[19,28,37,46]
    assert 37-36==1 and 37-2<36 and 28-12==16
    assert hi+18-171<0 and hi+27-171-4<0
    assert all(hi+9*(b-1)<=68*b for b in (3,4))
    assert hi+9<98+68 and hi-90<68 and hi-45<114
    assert f(6,3,1,2)==36 and f(7,3,1,2,-7)>36
    assert J+f(-3,-2,0,-1,1)==7 and w(-3,-2,0,-1)==-4
    assert w(-3,-3,0,-2)==15 and z(-3,-3,0,-2)==9
    assert 19+e(3)==5 and 19+star(3,2)-6==50
    assert f(-7,-6,0,-3)==0
    assert 19+f(-2,-3,1,-1)==10<12
    assert 19+f(-4,-5,0,-2,1)==17
    assert 17+f(-3,-3,0,-2,1)==126
    assert [J+f(-4,-5,b-1,-2,2) for b in range(1,5)]==[35,44,53,62]
    assert hi-122==24
    assert 53-45==8 and 53-45-6<6 and 53-45-9<0
    assert 53-49<6 and 53-6<49
    assert 44-6==38 and 44-36==8
    assert w(-1,-2,1,0)==-15
    print("PASS 2-4.3 and 4.4 integer bounds, k=9, c-term=6.")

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
