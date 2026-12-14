"""Exact local checks for Draft 43, Sections 3.1-4.3. Run with the Draft 42 package."""
from itertools import combinations,product
from collections import Counter
from check757_v41_21 import U,L,eight,leaf,deg,near,covers,compatible
from check757_v42_incompat import exact,marks

if not __debug__:
    raise RuntimeError("Enable assertions.")

def exact_single_edge():
    out=Counter()
    for E in exact():
        D=deg(E);n=len(D)
        t={3:1,10:4,17:7}[n]
        C=compatible(covers(E,t),n)
        for p in combinations([x for x in D if D[x]<3],3):
            if any(near(E,a,b) for a,b in combinations(p,2)):continue
            F=E+[p]
            q=C[p[0]]|C[p[1]]|C[p[2]]
            assert q
            degF=deg(F)
            A=[(u,v) for u,v in combinations(D,2) if max(degF[u],degF[v])<3 and near(F,u,v)]
            out[n,'edges']+=1
            for a,b in combinations(A,2):
                if set(a)&set(b):continue
                out[n,'pairs']+=1
                assert any(C[x]&C[y]&q for x,y in product(a,b))
    print(out)
    return out

def rankR(E):
    V=marks(E)
    D={v:set().union(*(set(e) for e in E if v in e)) for v in V}
    for s in range(len(V),-1,-1):
        if any(all(not D[i]&D[j] for i,j in combinations(W,2))
               for W in combinations(V,s)):return s

def two_blocks():
    out=Counter()
    for i,A in enumerate(eight()):
        assert not marks(A)
        C=compatible(covers(A,3),8)
        D=deg(A)
        for p in D:
            if D[p]>2:continue
            l=[x for x in D if D[x]<3 and not C[p]&C[x]]
            assert all(C[u]&C[v] for u,v in combinations(l,2))
            assert all(not near(A,u,v) or any({u,v,p}==set(e) for e in A)
                       for u,v in combinations(l,2))
        for x,y in combinations(D,2):
            if max(D[x],D[y])>2 or near(A,x,y):continue
            blockers=[p for p in D if D[p]<3 and not C[p]&(C[x]|C[y])]
            if not blockers:continue
            p,=blockers
            out['obstruction',i]+=1
            assert D[p]==1 and set(leaf(A))<={x,y,p}
            assert near(A,p,x) or near(A,p,y)
            for G in ([(0,1,2)],U,L):
                B=[tuple(u+8 for u in e) for e in G]
                for s in leaf(B):
                    E=list(A)+B+[(x,y,s)]
                    n=len(deg(E))
                    b,c=next([v for v in e if v!=s] for e in B if s in e)
                    assert set(leaf(E))<={p,b,c}
                    assert not near(E,p,s) and near(E,b,c)
                    assert all(near(E,p,v) or any(near(E,p,a) and near(E,a,v) for a in deg(E)) 
                               for v in (x,y,s))
                    R=rankR(E)
                    assert R<=1
                    # The unordered pair placed on the z-edge must be nonadjacent.
                    # Therefore it is {p,s}. Swapping the two arms relabels q,r.
                    P,q,r,z=range(n,n+4)
                    J=E+[(P,q,r),(q,z,b),(r,z,c),(z,p,s)]
                    assert max(deg(J).values())<=3
                    assert leaf(J)==[P] and rankR(J)<=1
                    out['join',n]+=1
    print(out)
    return out

def arms():
    out=Counter()
    for A in (U,L):
        w,=leaf(A)
        T=next(e for e in A if w in e)
        z,a=[x for x in T if x!=w]
        B=[e for e in A if e!=T]
        for z,a in ((z,a),(a,z)):
            for style,J in enumerate((
                B+[(w,10,11),(10,12,z),(11,12,a)],
                B+[(w,10,11),(10,z,12),(11,z,a)]
            )):
                assert not marks(J)
                out[style]+=1
    print(out)
    return out

if __name__=='__main__':
    assert arms()=={0:4,1:4}
    assert exact_single_edge()=={(10,'edges'):41,(17,'edges'):1958,
                                 (10,'pairs'):204,(17,'pairs'):29844}
    assert two_blocks()=={('obstruction',0):3,('obstruction',1):2,
                          ('join',11):15,('join',18):10}
    print('PASS exact tables, two-block joins, and arm restorations')
