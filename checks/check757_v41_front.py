"""Exact counts for Sections 2-4. No numerical approximations.
These checks do not validate the proof of the induction or prior results.
"""
from itertools import combinations,product
from collections import Counter
if not __debug__:
    raise RuntimeError("Use CPython 3 without -O.")


def check(k,s,leaf,unique,k23):
    A,B,D,C,E=6*k-9,5*k-12,24*k-45,12,18-k
    def delta(n,m,c,t,loss=0):
        W=6*n+5*m+c-24*t
        Z=3*n+4*m+2*c-15*t
        omega=k*W-3*Z+E*c+loss
        assert omega==A*n+B*m+C*c-D*t+loss
        return omega
    def star(j,b,used=1,i=0,loss=1):
        return delta(-1-i,-j,b-1,-used,loss)
    def edge(b):
        return delta(0,-1,b-1,0,1)
    a=star(3,1)
    t=star(2,1)
    J=s+a
    h=-star(1,2,0)
    d=-star(2,4,0)
    q=-delta(1,1,0,1,1)
    twin=-star(1,1,0,1)
    paired=-delta(2,2,0,1,3)
    basic=-delta(-2,-3,1,-1)
    exc=basic+2*E
    compat=30 if k==13 else 27
    top=k23
    # 2, 3.1
    assert delta(3,1,1,1)==E
    assert q+star(2,3,0)<0
    assert J+star(3,6)<2*h and J+star(3,3)<=h+12 and J+star(3,2)<=h
    assert J+star(3,4,i=2)<0
    assert top+star(2,4)<2*h and top+star(2,2,i=1)<=h
    initial=h-t
    assert initial+star(2,2)==h+12
    assert initial+star(3,2,i=1)<=0
    assert basic==initial+2
    assert compat+edge(3)<E
    assert compat+star(3,1,i=1)<E
    assert compat+t+star(1,1,0)<E
    assert compat+star(3,2,i=1)<=basic and compat+t+star(1,2,0)<=basic
    assert compat+star(2,2)<q
    assert compat+star(2,2)-d<E
    # 3.2
    raw=q-star(2,2)
    low3=h+12+raw
    classify=low3-star(2,2)
    minimal=-delta(-3,-2,0,-1)
    assert raw+edge(3)<=basic and raw+edge(2)<=0
    assert raw+t-2*A<=0 and raw+t-A<=h
    assert low3+star(2,2,0)<=0 and low3+star(2,3,0)<=basic
    assert classify+edge(3)<=raw and classify+edge(2)<=basic
    assert classify+t-A<=h and classify+t-2*A<=basic and classify<=A-3
    assert q-t<=classify and q-t+edge(1)<=0
    assert q-t+star(3,4,i=2)<0 and q-t+t-2*A<=basic
    # 3.3
    if k==12:
        assert 146+star(2,2,0)==0
        assert 146+star(2,3,0)<=basic and 146+star(1,1,0)<=minimal
        assert 49+star(2,2)==146 and 49+edge(2)<=basic
        assert 49+t-q<E and 49+edge(1)<E
    high3=h+13+minimal+E
    assert high3+star(2,3,0)<=exc
    assert high3+star(2,2,0,loss=0)==2*E
    assert high3+star(1,1,0,loss=0)==minimal+E
    assert high3+star(1,1,0)+t-q<E
    assert top+edge(3)<=minimal and top+edge(2)-exc<E
    assert top+t-2*A<=exc and top+t-A<=h and top+t<=high3
    assert top+star(2,2)-high3<E
    assert top-A+1<E
    # 4.1, 4.2
    arms=delta(-3,-3,0,-2,2)
    narrow=unique+arms
    wide=J+arms
    assert narrow-twin<E and narrow+delta(0,1,0,1,3)<=0
    assert narrow+star(2,3,0)<=minimal
    assert narrow+star(2,1,0)<=exc and narrow+star(2,1,0)<=leaf
    assert narrow+star(2,2,0)-(k==13)-paired<=2*E
    assert wide+3*C<D and wide+2*C<=3*h
    assert wide+C<=h+q
    assert delta(6,3,1,2)>=J
    assert wide-2*A<=h and wide-A<=low3
    assert J+delta(-3,-2,0,-1,1)<=E
    # 4.3
    dprime=unique+star(3,2)-E
    assert dprime<=top and dprime+t-q<=leaf and dprime+edge(1)<=leaf
    V=top+edge(1)-1
    assert leaf-1+delta(-4,-5,0,-2,1)<=V
    loss=2 if k==13 else 0
    assert V+delta(1,0,1,0,1)<h
    assert V+delta(2,0,1,0,2)<high3
    sumAB=V+delta(3,1,1,1,loss)
    assert sumAB<exc and sumAB-E<leaf
    assert V+delta(-2,-3,0,-1,5)<0
    newbound=V+delta(-2,-3,1,-1,5)
    assert newbound<=E and newbound-7<0
    for left in range(3,6):
        # Two components after replacement. Once both are all-strong,
        # all eight positions are distinct, with at most one on the new edge.
        for onedge in [None,*range(8)]:
            for block in (range(left),range(left,8)):
                newmarks=sum(i!=onedge for i in block)
                assert newmarks>=2 and newbound-newmarks<E
            assert newbound-sum(i!=onedge for i in range(8))<0
    assert V+delta(-3,-2,0,-1,5)<0
    a0=s-edge(1)
    for cur in range(a0+1,top+1):
        assert cur+edge(1)+delta(-4,-4,0,-2,2)<=cur-1
    # 4.4
    z=[wide+star(2,b,0)-(k==12) for b in (1,2,3,4)]
    assert z[2]-A<E and z[2]-top<E
    if k==12:
        assert z[1]-E<minimal+E
    assert z[1]-E+edge(1)<E
    assert z[1]-E+t-q<E
    assert z[1]-minimal-E<s
    print("PASS k",k,"compat",exc,"unavailable",high3,
          "Dprime",dprime,"interface",sumAB,"K23",top,"U",wide,"z",z)


def blocks():
    """After removing an unavailable degree-two vertex, let 4 be another
    designated point in block 0. To be conservative, treat the four
    positions as distinct from 4 (a coincidence only helps).
    A singleton can always be chosen. One prescribed point can be chosen
    while hitting an entire nonadjacent pair. Try all incompatibilities
    respecting this rule. In a two-block obstruction, both pairs must be
    split, the designated point must be incompatible with both positions
    in block 0, and block 1's positions must be incompatible.
    """
    hits=Counter()
    for bins in product(range(2), repeat=4):
        if len(set(bins))<2:
            continue
        group=bins+(0,)
        edges=[ij for ij in combinations(range(5),2) if group[ij[0]]==group[ij[1]]]
        for mask in range(1<<len(edges)):
            bad={e for i,e in enumerate(edges) if (mask>>i)&1}
            def compatible(i,j):
                return tuple(sorted((i,j))) not in bad
            def can(S):
                if len(S)<=1:
                    return True
                if len(S)==2:
                    return compatible(*S)
                # No assumptions on three simultaneously selected points.
                return False
            if any(group[Q[0]]==group[Q[1]]==group[t]
                   and not any(compatible(i,t) for i in Q)
                   for Q in ((0,1),(2,3)) for t in range(5)):
                continue
            if any(all(can([i for i in (q,r,4) if group[i]==k]) for k in (0,1))
                   for q,r in product((0,1),(2,3))):
                continue
            assert group[0]!=group[1] and group[2]!=group[3]
            assert all(not compatible(i,4) for i in range(4) if group[i]==0)
            assert not compatible(*[i for i in range(4) if group[i]==1])
            hits[bins]+=1
    assert len(hits)==4
    print("Unavailable-point allocation PASS", sorted(hits.items()))


def four_cross():
    grid=list(product((0,1),(2,3)))
    for q,r in grid:
        fillers={1-q,5-r}
        assert len(fillers)==2
        assert all(fillers.intersection(pair) for pair in grid if pair!=(q,r))
    # Tight union T: removing j edges on z, losing z and i other points.
    for j in (1,2):
        for i in range(2*j+1):
            interface=3*(1+j-i)-(3+2*j-i)
            assert interface==j-2*i<=2
            if 3*(1+j-i)>=7:
                assert j==2 and i==0
    print("Four cross-edges and tight-union interface count PASS")


if __name__=="__main__":
    check(13,10,20,23,70)
    check(12,8,18,21,64)
    blocks()
    four_cross()
