"""Erdos #757, draft 28. Standalone exact audit. Python >=3.10, standard library.
Uses the eleven integer coordinates of each block, not the hex certificates.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product

if not __debug__:
    raise SystemExit("Run without -O.")


def orientation_check():
    E=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(2,4,6)]
    c=Counter()
    for q in product(range(3),repeat=5):
        L=[[Q(2*(e[k]==i)-(i in e and e[k]!=i)) for i in range(7)] for e,k in zip(E,q)]
        U={}
        def rem(x):
            for j,l in U.items():
                if x[j]:x=[a-x[j]*b for a,b in zip(x,l)]
            return x
        for r in L:
            x=rem(r)
            if any(x):
                j=next(i for i in range(7) if x[i])
                U[j]=[a/x[j] for a in x]
        y=[rem([int(i==j) for i in range(7)]) for j in range(7)]
        if len({tuple(v) for v in y})<7:
            c['coincide']+=1
            continue
        pairs={tuple(a+b for a,b in zip(s,t)) for s,t in combinations(y,2)}
        assert len(pairs)<21
        c['equal sum']+=1
    assert c=={'coincide':204,'equal sum':39}
    print("F7 orientations",dict(c))


def det(M):
    if not M:return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in M[1:]]) for i,x in enumerate(M[0]))


def prices():
    for k in (1,2,3):
        d=Counter()
        for v in combinations(list(product((0,1),repeat=k)),k+1):
            a=abs(det([tuple(i-j for i,j in zip(w,v[0])) for w in v[1:]]))
            d[a]+=1
            if a>1:
                assert k==3 and a==2 and len({sum(w)%2 for w in v})==1
        assert max(d)==(2 if k==3 else 1)
        print("dimension",k,dict(d))
    for D,J in product(range(0,10),range(4)):
        assert (2*D-12+9*J<0)==((D<=1 and J<=1) or (2<=D<=5 and J==0))


# These coordinates are in the old labeling. The last two entries of each row below
# give the exit indices. For blocks 2,...,14 the entrance indices are 9 and 10.
DATA=(
    ((143, 0, 226, 166, 124, 162, 62, 106, 114, 98, 134), (2, 3)),
    ((119, 0, 208, 178, 76, 162, 152, 148, 116, 156, 134), (2, 3)),
    ((124, 136, 112, 96, 68, 176, 90, 0, 48, 228, 107), (7, 8)),
    ((94, 136, 52, 104, 168, 68, 114, 0, 60, 242, 81), (6, 8)),
    ((94, 112, 76, 80, 144, 56, 66, 0, 72, 194, 75), (7, 8)),
    ((74, 108, 40, 64, 152, 80, 54, 0, 96, 230, 77), (6, 7)),
    ((42, 41, 43, 61, 21, 117, 80, 65, 89, 0, 192), (7, 8)),
    ((88, 104, 72, 44, 164, 100, 0, 102, 36, 240, 95), (6, 8)),
    ((38, 24, 52, 48, 0, 104, 58, 160, 64, 19, 282), (6, 8)),
    ((74, 56, 92, 52, 28, 60, 30, 132, 0, 51, 190), (6, 8)),
    ((106, 125, 87, 53, 153, 89, 97, 88, 121, 0, 200), (6, 7)),
    ((38, 37, 39, 19, 105, 55, 59, 80, 71, 0, 172), (6, 7)),
    ((106, 128, 80, 176, 108, 88, 84, 54, 0, 246, 107), (7, 8)),
    ((94, 140, 104, 176, 96, 52, 48, 114, 0, 258, 95), (6, 8)),
    ((90, 83, 101, 45, 141, 121, 97, 112, 73, 0, 192), (6, 8)),
)


def options(i):
    a,tail=DATA[i]
    idx=((0,1) if i<2 else (9,10))+tail
    b=[a[y] for y in idx]+[a[y] for y in range(11) if y not in idx]
    assert len(set(b))==11
    for T in combinations(b,4):
        assert len({abs(x-y) for x,y in combinations(T,2)})>=5
    E=[]
    for u in combinations(range(11),3):
        x,y,z=sorted(b[j] for j in u)
        if x+z==2*y:E.append(sum(1<<j for j in u))
    assert len(E)==9
    P=[]
    for z in range(16):
        L=[]
        for k in range(8):
            for t in combinations(range(7),k):
                S=z+16*sum(1<<h for h in t)
                if all(S&m for m in E) and not any(set(prev)<=set(t) for prev in L):
                    L.append(t)
        assert L
        P.append(L)
    return P


def tables():
    # row/column order: 00,10,01,11, encoded by 0,1,2,3.
    d=(2,3,3,1)
    def gen(i,left,L):
        if i==3:
            assert sum(left)==d[3]
            yield tuple(L+[3+4*j for j,x in enumerate(left) for _ in range(x)])
            return
        for row in product(*(range(min(d[i],x)+1) for x in left)):
            if sum(row)==d[i]:
                yield from gen(i+1,tuple(x-y for x,y in zip(left,row)),
                               L+[i+4*j for j,x in enumerate(row) for _ in range(x)])
    yield from gen(0,d,[])


def ok(P,T):
    z=sorted(T,key=lambda r:(len(P[r]),r))
    low=[sum(len(P[x][0]) for x in z[k:]) for k in range(10)]
    if low[0]>28:return False
    @lru_cache(None)
    def extend(k,a,lo):
        if k==9:return True
        l=P[z[k]]
        for i in range(lo,len(l)):
            t=l[i]
            if sum(a)-len(t)<low[k+1]:break
            if any(a[x]==0 for x in t):continue
            b=list(a)
            for x in t:b[x]-=1
            lower=i if k<8 and z[k]==z[k+1] else 0
            if extend(k+1,tuple(b),lower):return True
        return False
    ans=extend(0,(4,)*7,0)
    extend.cache_clear()
    return ans


def classify():
    T=list(tables())
    assert len(set(T))==len(T)==227
    assert sum(3 not in t for t in T)==173
    col=[{0,1,2,3},{0,4,5,6},{1,4,7,8}]
    types=set()
    for a,b in permutations(range(3),2):
        p=(0,1,a,b)
        S=[sum((j in col[c])<<i for i,c in enumerate(p)) for j in range(9)]
        types.add(tuple(sorted(S,key=lambda z:(z%4,z//4))))
    assert len(types)==6 and types<=set(T)
    win=[]
    for i in range(15):
        P=options(i)
        accepted={t for t in T if ok(P,t)}
        assert types<=accepted
        if i in [3,4,10,12,13]:
            assert accepted=={t for t in T if 3 not in t}
        if i==3:
            assert [z.bit_count()+len(P[z][0]) for z in range(16)]==[
                4+int(bool(z&3))+int(z>=12)+int(z==3) for z in range(16)]
        win.append(len(accepted))
    assert win==[227,227,227,173,173,227,222,227,227,227,173,172,173,173,227]
    print("of 227 tables per block",win)
    print("successes",sum(win),"of",len(T)*len(DATA))


def chain_costs():
    # Recompute the 51-point optima by boundary DP. Record the exact
    # input/output masks and the presence or absence of the middle anchor.
    INF=99
    costs={}
    for j in range(4):
        P=options(j//2)
        left=(0,1) if j%2 else (1,0)
        right=(3-j%2,2+j%2)
        for pos in range(2,11):
            L=[[INF]*4 for _ in range(4)]
            K=[[INF]*4 for _ in range(4)]
            for z in range(16):
                a=sum(((z>>v)&1)<<i for i,v in enumerate(left))
                b=sum(((z>>v)&1)<<i for i,v in enumerate(right))
                for t in P[z]:
                    S=z+sum(1<<(v+4) for v in t)
                    r=S.bit_count()-a.bit_count()
                    L[a][b]=min(L[a][b],r)
                    if pos>=4 or (z>>pos)&1:
                        K[a][b]=min(K[a][b],r+int(not ((S>>pos)&1)))
            costs[j,pos]=K
        costs[j,None]=L
    def merge(A,B):
        return tuple(tuple(min(a+b for a,b in zip(row,col))
                    for col in zip(*B)) for row in A)
    c=Counter()
    for word in product(range(4),repeat=5):
        for b in range(2,47):
            i,p=divmod(b-2,9)
            mat=[costs[j,p+2 if h==i else None] for h,j in enumerate(word)]
            M=mat[0]
            for T in mat[1:]:M=merge(M,T)
            # A solution of size 21 requires all three old anchors. Row 3
            # fixes the first two, K has forced the anchor at position b.
            val=min(22,2+min(M[3]))
            assert val==21+int(b in (4,5,6))
            c[val]+=1
    assert c=={21:43008,22:3072}
    print("boundary DP",dict(c))


if __name__=="__main__":
    orientation_check()
    prices()
    chain_costs()
    classify()
    print("CHECKS PASSED")
