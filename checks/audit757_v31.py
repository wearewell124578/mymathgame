"""An audit of the discrete implications in draft 31. No imports from the other verifier.
The inputs are D, vertex counts, interface status, and small incidence patterns.
It does not verify the older theorems or exhaust graphs on 61 vertices.
"""
from itertools import combinations,product
from collections import Counter
if not __debug__:raise SystemExit('Use assertions.')


def candidates(d,excess):
    for n in range(5,61):
        if (4*n-excess)%9:continue
        p,remainder=divmod(2*n+16*excess-27*d,3)
        if remainder or p<d-2:continue
        m=n-d
        tau=(4*n-excess)//9
        if m>=tau>0 and 3*m>=n:
            yield n,p


def audit_rows():
    cross=0
    final=[]
    for D in range(10):
        for d in (2,3):
            for (u,p),(v,q) in product(candidates(d,D),candidates(5-d,9-D)):
                if u+v!=63:continue
                assert p+q==45
                if q>=31 and D<=5:
                    cross+=1
                    if p<=1 and u==7*d-11:
                        assert u==10 and v==53
                    if p==9:assert d==3 and u-3 in (27,51)
                    if p>=9 and q>=35 and d==2:
                        assert p==10 and v-2 in (27,51)
                    if p==14:assert (d,v-1,q)==(2,30,31) or (d,v-1,q)==(2,54,31)
                if d!=2 or D>7:continue
                if min(D,9-D)>=4 and min(p,q)>=22:
                    assert (u,v,p,q)==(28,35,22,23)
                if p>=26 and D>=4:
                    if q<=12:
                        assert v!=6
                        continue
                    if p==26 or u==13:continue
                    assert q-13<=4
                    final.append((u,v,True))
                if q>=26 and D<=5:
                    if p<=4:
                        if p==0 or u-1==13:continue
                        assert u-1==24
                    else:
                        f=(2*(v+1)+16*(9-D-5)-27*3)//3
                        assert f==q-26<=13
                        if f<13 or v+1==52:continue
                    final.append((u,v,False))
    assert cross==26
    assert sorted(final)==[(24,39,True),(25,38,False),(35,28,True),
                            (36,27,False),(37,26,True)]
    print("D enumeration:",cross,sorted(final))


def small_configurations():
    # Partition four leaves into pairs without within-pair adjacency.
    patterns=0
    for edge in product(range(4),repeat=4):
        if max(Counter(edge).values())>2:continue
        patterns+=1
        assert any(edge[0]!=edge[j] and
                   len({edge[i] for i in range(1,4) if i!=j})==2 for j in (1,2,3))
    print("leaf patterns",patterns)
    # A split at one F7 vertex yields a path of length at most three.
    F=[{0,1,2},{0,3,4},{0,5,6},{1,3,5},{2,4,6}]
    cases=0
    for x in range(7):
        for a,b in combinations([e for e in F if x in e],2):
            assert any(x not in f and f&a and f&b for f in F)
            cases+=1
    assert cases==9
    print("F7 edge pairs",cases)


def block_placements():
    # The two pairs are (0,1),(2,3). Each position belongs to one of
    # two components. For a target point in component c, test whether
    # one can cover both pairs under just the following guaranteed moves:
    # a free component can hit any touching pair; with a whole pair it
    # can also specify one extra point. A forced component can hit a whole pair.
    whole=split=0
    for blocks in product((0,1),repeat=4):
        if len(set(blocks))!=2:continue
        supports=[set(blocks[:2]),set(blocks[2:])]
        def possible(c):
            for choice in product(*supports):
                works=True
                for j in (0,1):
                    ids=[i for i,a in enumerate(choice) if a==j]
                    if not ids:continue
                    if j==c:
                        works &= len(ids)==1 and len(supports[ids[0]])==1
                    elif len(ids)==2:
                        works &= any(len(supports[i])==1 for i in ids)
                if works:return True
            return False
        if 1 in map(len,supports):
            whole+=1
            assert all(possible(c) for c in (0,1))
        else:
            split+=1
            assert all(not possible(c) for c in (0,1))
    assert (whole,split)==(10,4)
    print("component placements: whole or split",whole,split)


def profile_check():
    # Price above minimum to REQUIRE a port subset: empty, x, y, both.
    # Free choices can always be supplemented by a single point.
    profiles=[]
    for a,b in product((0,1),repeat=2):
        for c in range(max(a,b),min(a,b)+2):
            profiles.append((0,a,b,c))
    # For two sides the greatest saving is max(|M|-priceA(M)-priceB(M)).
    # This follows also by restricting a global cover to both parts.
    def saving(A,B):
        return max(m.bit_count()-A[m]-B[m] for m in range(4))
    cheap=(0,0,0,1)
    costly=(0,1,1,1)
    assert saving(cheap,costly)==0
    assert 2-cheap[3]-costly[3]==0
    assert all(saving(A,B)>=1 for A,B in product(profiles,repeat=2)
               if any(not (A[i] or B[i]) for i in (1,2)))
    # Account for a prescribed collection of marked vertices on side J.
    # Only their required interface choice matters for the second side.
    # Test every (truncated) exact J price vector, including forbidden states.
    # Entries of the second-side profile are prices for states or supersets.
    for f in product(range(5),repeat=4):
        for T in (cheap,costly):
            g=[min(f[i] for i in range(4) if (i&m)==m) for m in range(4)]
            combined=min(g[m]+T[m]-m.bit_count() for m in range(4))
            if T==costly:assert combined==min(f[0],f[1],f[2],f[3]-1)
            else:assert combined==min(f[0],f[1]-1,f[2]-1,f[3]-1)
    # L and M are the pairs of true endpoints on the two external edges.
    # q records which pairs have been hit by a cover of R.
    for f in product(range(5),repeat=4):
        direct=min(f[q]+costly[m] for q,m in product(range(4),repeat=2) if q|m==3)
        assert direct==min(min(f)+1,f[3])
    print("two-port identities",2*5**4,"external pair identities",5**4)


if __name__=="__main__":
    audit_rows()
    small_configurations()
    block_placements()
    profile_check()
    print("CHECKS PASSED")
