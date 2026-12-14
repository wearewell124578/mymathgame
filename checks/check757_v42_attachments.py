"""Finite arithmetic and cover assignments for the v42 attachment proof.
No imports beyond the standard library.  Use Python 3.10+ with assertions on.
"""
from itertools import combinations, product
from collections import Counter


def g(n,m,t):
    return 35*n+24*m-129*t


def WZ(n,m,t):
    return 6*n+5*m+1-24*t,3*n+4*m+2-15*t


def cuts():
    for d,t in ((2,16),(3,19)):
        n=7*d+22
        m=n-d
        assert WZ(n,m,t)==(3,6) and g(n,m,t)==8+2*d
        # Disjoint arms, then deletion of an unavailable degree-two vertex.
        U=(n-3,m-3,t-2)
        assert g(*U)==89+2*d
        if d==2:
            assert (n-4,m-5,t-2)==(32,29,14)
        # Intersecting arms, then two unavailable vertices after deleting x.
        D=(n-4,m-4,t-2)
        J=(n-5,m-6,t-3)
        K=(n-4,m-5,t-2)
        assert g(*D)==30+2*d and g(*J)==76+2*d <83
        assert g(*K)==6+2*d and WZ(*K)==(2,4)
        assert g(n-7,m-6,t-3)==6+2*d
        print('R, U, D, J, K:',(n,m,t),U,D,J,K)
    tight={(n,t,g(n,n-2,t),*WZ(n,n-2,t))
           for n in range(3,37) for t in range(1,n)
           if 0<=g(n,n-2,t)<=12 and min(WZ(n,n-2,t))>=0}
    assert tight=={(3,1,0,0,0),(14,6,4,1,2),(25,11,8,2,4),(36,16,12,3,6)}
    print('Possible tight pieces of K:',sorted(tight))


def triangles():
    # 0,1,2 = x,y,z. 3,4,5,6 model a,b plus arbitrary vertices of the core.
    for extra in [[(0,1,2),(0,3,4)],[(0,1,3),(0,2,4)]]:
        c=[]
        for pair in combinations(range(3,7),2):
            for u in range(3):
                S=set(pair+(u,))
                if all(S.intersection(e) for e in extra):
                    c.append(S)
        forbid={s for s in combinations(range(7),2) if not any(set(s)<=C for C in c)}
        assert forbid=={(0,1),(0,2),(1,2)}
        print('External edges and incompatible pairs:',extra,sorted(forbid))


def profiles():
    # Use v41 degree-four classification only as mathematical input.
    data={}
    for n in range(3,47):
        for d in range(2,n):
            for t in range(1,n):
                z=g(n,n-d,t)
                w,q=WZ(n,n-d,t)
                if not (2*(d-2)<=z<=14 and w>=0 and q==2*w): continue
                if w==0 and n>17: continue
                assert n not in data
                data[n]=(d,t,w)
    pairs=[(i,j) for i,j in combinations(sorted(data),2)
           if i+j==46 and tuple(sum(a) for a in zip(data[i],data[j]))[:2]==(5,20)]
    assert 40 not in data and data[46]==(5,20,2)
    assert pairs==[(3,43),(10,36),(14,32),(21,25)]
    assert data[36][0]==2 and data[10][2]==0 and data[21][2]==1 and data[32][2]==2
    print('Initial two-piece sizes:',pairs)
    slots=[(k,a) for k in range(1,9) for a in range(k+1) if 3*k+a<=6+k]
    assert slots==[(1,0),(1,1),(2,0),(2,1),(2,2),(3,0)]
    assert all(3*k>6+k for k in range(4,48))
    print('Degrees and single-edge charges:',slots)
    assert g(39,36,17)==36 and g(38,36,17)==1
    assert g(44,42,19)==97 and g(43,40,19)==14
    for a in (0,1):
        # Each external star has two or three positions on the private triple.
        k=3-a
        crosses=list(range(k))
        ends=[(i,10+i) for i in crosses]
        loops=[(20+2*j,21+2*j) for j in range(4-k)]
        core=[v for v in sum(ends+loops,()) if v>=10]
        for m in range(1<<len(core)):
            S={p for j,p in enumerate(core) if m>>j&1}
            good=any(all((S|{i}).intersection(e) for e in ends+loops) for i in range(3))
            assert good==(sum(10+i in S for i in crosses)>=k-1 and all(S.intersection(e) for e in loops))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not run with -O.')
    cuts()
    triangles()
    profiles()
    print('Attachment checks passed')
