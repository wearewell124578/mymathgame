"""Draft 43. Two lower-order leaf lemmas and splits in the 44-vertex block."""
from itertools import product, combinations
from check757_v42_forty import g, parts
from check757_v41_21 import M,U,L,atoms,joined,label,covers,deg,near,hit,compatible


def sizes(arg,limit):
    return {tuple(b[0] for b in p) for p in parts(*arg) if len(p)<=limit}


def tables():
    for i,items in enumerate([
        [(33,28,14,21),(29,24,12,43),(29,23,12,19),(30,25,12,102)],
        [(37,33,16,23),(33,29,14,45),(33,28,14,21),(34,30,14,104)]
    ]):
        for n,m,t,h in items:
            assert g(n,m,t)==h
        n,m,t,h=items[1]
        assert h-46<0 and h+46<94 and h+46-83<=8
        assert sizes((n-1,m,t),1)==set()
        assert sizes((n-5,m-5,t-2),1)==set()
        assert g(n-4,m-5,t-2)==41+2*i
        q=(n-2,m-4,t-1)
        expected=[{(10,17),(3,10,14)},
                  {(14,17),(3,3,25),(3,14,14)}][i]
        assert sizes(q,3)==expected
        print(q,sorted(expected))
        q=(n,m-1,t)
        expected=[{(29,),(3,26),(10,19),(12,17),(14,15),(3,3,23),(3,12,14)},
                  {(33,),(3,30),(8,25),(10,23),(14,19)}][i]
        assert sizes(q,3)==expected
        assert all(sum(18*w-3*z for _,_,_,w,z in p)<=57
                   for p in parts(*q) if len(p)<=3)
        print(q,sorted(expected))
    assert {x for x in sizes((47,40,20),2) if len(x)==2}=={
        (3,44),(10,37),(14,33),(17,30),(22,25)}


def cover17():
    graphs=[M,atoms['I31'],atoms['I13']]
    graphs.extend(E for A,B in product((U,L),repeat=2) for E in joined(A,B))
    assert len(graphs)==19
    total=[0,0]
    for E in graphs:
        E=label(E)
        d=deg(E)
        assert len(E)==13 and len(d)==17 and not covers(E,6)
        D=[x for x in d if d[x]==2]
        assert len(D)==12
        s=compatible(covers(E,7),17)
        pos=[(hit((x,y)),s[x]|s[y],int(near(E,x,y))) for x,y in combinations(D,2)]
        for (p,P,a),(q,Q,b),(r,R,c) in combinations(pos,3):
            if (p&q or q&r or r&p) or a+b+c>1:
                continue
            assert P&Q&R
            total[a+b+c]+=1
    assert total[0]==134367 and total[1]>0
    print('17-point tables: zero and one adjacent pair', total)


def four_pairs():
    for k in (2,3):
        # Component 0 has capacity two. In the two-component case the
        # second component here is also fully compatible.
        for s in product(range(1,2**k),repeat=4):
            if any(sum(bool(a & (1<<i)) for a in s)<2 for i in range(k)):
                continue
            def works(q):
                if any(not (a & (1<<b)) for a,b in zip(s,q)):
                    return False
                if max(q.count(i) for i in range(k))>2:
                    return False
                if k==2:
                    return True
                return all(q.count(i)<=1 or
                           all(a==1<<i for a,b in zip(s,q) if b==i)
                           for i in (1,2))
            assert any(works(q) for q in product(range(k),repeat=4)),s


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions.')
    tables()
    cover17()
    four_pairs()
    print('Lower-order leaf and split checks PASS')
