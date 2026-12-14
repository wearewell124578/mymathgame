"""Small profiles and elementary assignment checks in the 41-vertex lemma."""
from itertools import combinations_with_replacement, product
from check757_v42_forty import parts, g


def profiles(arg, k):
    return {tuple(a[0] for a in blocks) for blocks in parts(*arg) if len(blocks)<=k}


def check():
    cases=[
        ((41,32,17),10,3,{(10,14,17)}),
        ((39,30,16),21,2,{(3,36),(10,29),(17,22)}),
        ((37,28,15),32,2,{(37,),(3,34),(8,29),(10,27),(14,23),(15,22),(17,20)}),
        ((35,25,14),19,3,{(3,3,29),(3,10,22),(3,15,17),(8,10,17),(10,10,15)}),
        ((34,26,14),8,2,{(17,17)}),
        ((27,20,11),6,2,{(10,17)})]
    for arg,h,k,old in cases:
        assert g(*arg)==h
        assert profiles(arg,k)==old
        print(arg, h, sorted(old))
    assert profiles((27,20,11),3)=={(10,17),(3,10,14)}
    for n,m,t,h in [(27,21,11,30),(34,27,14,32),(41,33,17,34)]:
        assert g(n,m,t)==h
        assert (6*n+5*m+1-24*t,3*n+4*m+2-15*t)==(4,2)
        assert h+22<59 and h+46<83 and h+46<94
        for p in parts(n,m-1,t):
            if len(p)<=3:
                if len(p)==2:
                    assert tuple(q[0] for q in p) in ((10,17),(17,17))
                else:
                    assert sorted(q[3] for q in p)==[0,0,1]
                    assert 14 in (q[0] for q in p)
        for p in parts(n-2,m-3,t-1):
            if len(p)<=2:
                assert sorted(q[3] for q in p)==[0,2]
                if 8 in (q[0] for q in p):
                    assert 17 in (q[0] for q in p)
    for p in parts(37,28,15):
        if len(p)==3:
            assert all((w,z) in {(4,2),(5,4)} for _,_,_,w,z in p if 18*w-3*z>=66)
    assert profiles((37,27,15),3)=={(3,17,17),(10,10,17)}
    assert profiles((23,15,9),3)=={(3,3,17),(3,10,10)}
    assert g(38,30,15)==115 and g(38,31,16)==10
    assert profiles((38,31,16),1)==set()
    assert g(37,29,15)==56 and g(36,27,14)==102
    assert g(36,29,15)==21
    for s in product((1,2,3),repeat=3):
        if min(sum(bool(a&b) for a in s) for b in (1,2))>=2:
            assert any(s[i]&2 and all(s[j]&1 for j in range(3) if i!=j)
                       for i in range(3))
    # Three blocks, one freely double-usable. Check the two-edge restoration.
    blocks=tuple(range(3))
    for a,b in combinations_with_replacement(blocks,2):
        for e in combinations_with_replacement(blocks,3):
            if len(set(e))==1:
                continue
            # A compatible prescribed pair is available already if a==b.
            assert any(all(
                (a,b,x,y).count(j)<=2 if j==2 else
                (x,y).count(j)==0 if (a,b).count(j)==2 else
                (a,b,x,y).count(j)<=1 or (e.count(j)==2 and x==j and y!=j)
                for j in blocks) for x,y in product(e,blocks))
    print('41-point profiles and assignments PASS')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions.')
    check()
