"""Erdos 757, draft 30. Python 3.10+. No external packages.
All coordinates and costs are integral (double prices for halves).
The analytic reductions in the note are not checked by this program.
"""
from itertools import combinations as choose, product
from collections import Counter
if not __debug__:
    raise SystemExit('Keep assertions enabled.')

BLOCKS = (
    (143,0,226,166,124,162,62,106,114,98,134),
    (119,0,208,178,76,162,152,148,116,156,134),
    (228,107,0,48,124,136,112,96,68,176,90),
    (242,81,114,60,94,136,52,104,168,68,0),
    (194,75,0,72,94,112,76,80,144,56,66),
    (230,77,54,0,74,108,40,64,152,80,96),
    (0,192,65,89,42,41,43,61,21,117,80),
    (240,95,0,36,88,104,72,44,164,100,102),
    (19,282,58,64,38,24,52,48,0,104,160),
    (51,190,30,0,74,56,92,52,28,60,132),
    (0,200,97,88,106,125,87,53,153,89,121),
    (0,172,59,80,38,37,39,19,105,55,71),
    (246,107,54,0,106,128,80,176,108,88,84),
    (258,95,48,0,94,140,104,176,96,52,114),
    (0,192,97,73,90,83,101,45,141,121,112),
)
EPS={3,4,10,11,12,13}
V=set(range(11))
I={0,1}
O={2,3}
def edges(A):
    assert len(set(A))==len(A)==11
    E=[]
    for four in choose(A,4):
        assert len({abs(a-b) for a,b in choose(four,2)})>=5
    for p,q,r in choose(range(11),3):
        x,y,z=sorted((p,q,r),key=A.__getitem__)
        if A[x]+A[z]==2*A[y]:
            E.append((y,x,z))
    assert len(E)==9 and len({e[0] for e in E})==9
    return E

def check_block(i,A):
    E=edges(A)
    roots=V-{e[0] for e in E}
    private=roots-I-O
    assert len(private)<=1 and O-roots and (not private or not O&roots)
    costs=[12]*16
    four,five=[],[]
    for n in range(12):
        for L in choose(range(11),n):
            S=set(L)
            if all(S.intersection(e) for e in E):
                m=sum(1<<v for v in S if v<4)
                costs[m]=min(costs[m],n-m.bit_count())
                assert n>=4
                if n==4:four.append(S)
                if n==5:five.append(S)
    assert all(any(o in s for s in four) for o in O)
    assert all(any(I|{o}<=s for s in five) for o in O)
    compat=sorted((v,o) for v in private for o in O if any({v,o}<=s for s in four))
    assert not private or compat
    assert compat=={3:[(10,3)],8:[(8,2),(8,3)]}.get(i,[])
    base=[4-(m&3==3)-bool(m&12) for m in range(16)]
    assert costs==[base[m]+(m==3 and i in EPS) for m in range(16)]
    # Test every possible local lower constraint on the chosen ports
    # and prices 0, 1/2, 1.  These are extra sanity tests only.
    for w in product(range(3),repeat=4):
        wmask=[sum(w[j] for j in range(4) if m>>j&1) for m in range(16)]
        for required in range(16):
            T=[m for m in range(16) if m&required==required]
            assert min(2*costs[m]+wmask[m] for m in T)==min(2*base[m]+wmask[m] for m in T)
    # Delete at most one incidence from each edge. Use a fixed four-set
    # on the surviving endpoints, with no help from replacement vertices.
    allcovers=(1<<len(four))-1
    masks=[[allcovers]+[sum(1<<j for j,s in enumerate(four) if (set(e)-{x})&s) for x in e] for e in E]
    hist=Counter()
    def scan(j,live,k):
        if j==len(E):
            if not live:hist[k]+=1
            return
        for idx,f in enumerate(masks[j]):
            scan(j+1,live&f,k+(idx>0))
    scan(0,allcovers,0)
    row=tuple(hist[j] for j in range(10))
    print(f'B{i:02} 4-covers={len(four):2} bad by number of edits={row}')
    return row

def params():
    rows=[]
    for D in (0,1,4,5):
        for r in range(58):
            for d in range(3,(2*r+16*D)//25+1):
                u=r+d
                if (4*u-D)%9:continue
                P=(2*r+16*D-25*d)//3
                assert P<=(13 if D<=1 else 35)
                assert P!=13 or D>1 or (u,r,d,D)==(52,49,3,1)
                if P>=(9 if D<=1 else 31):rows.append((u,d,r,D,P))
    assert sorted(rows)==[(52,3,49,1,13),(53,3,50,5,35),(54,3,51,0,9),
                          (55,3,52,4,31),(61,4,57,1,10)]
    print('parameters', sorted(rows))
    for t in range(12):
        for n,d,D in [(u+9*t,d,D) for u,d,r,D,p in rows]:
            m=n-d
            tau=(4*n-D)//9
            for a,b,k in product(range(3),repeat=3):
                P=13*(n-6*t-b)+9*(m-8*t-b-a)-48*(tau-3*t+k)
                assert 3*P==2*(m-9*t)+16*D-25*d-66*b-27*a-144*k
    assert [(n,(11*n-9)//24) for n in range(3,55) if (11*n-9)%24==0]==[(3,1),(27,12),(51,23)]
    assert 4*51-9*23==-3


from functools import lru_cache
from collections import defaultdict
from math import prod,comb
LO=6
# For B6 use its 3 contact vertices, for B10 its 4 ports.
# A bit in M indexes a local subset in order of increasing size.
def block(k,P):
    n=len(P)
    Q=P+tuple(sorted(V-set(P)))
    covers=sorted(range(2048),key=int.bit_count)
    byport=[sum(1<<j for j,m in enumerate(covers) if m%(1<<n)==v) for v in range(1<<n)]
    costs=[(m>>n).bit_count() for m in covers]
    hits={x:sum(1<<j for j,m in enumerate(covers) if (m>>i)&1) for i,x in enumerate(Q)}
    A=[]
    for x,y,z in edges(BLOCKS[k]):
        a,b,c=hits[x],hits[y],hits[z]
        A.append((a|b|c,b|c,a|c,a|b))
    out=defaultdict(list)
    w=[]
    def walk(i,M,d):
        if i==9:
            t=[]
            for pm in byport:
                L=M&pm
                t.append(costs[(L&-L).bit_length()-1] if L else 99)
            out[d,tuple(t)].append(tuple(w))
            return
        walk(i+1,M&A[i][0],d)
        if d<LO:
            for v,h in zip(edges0[i],A[i][1:]):
                w.append((i,v))
                walk(i+1,M&h,d+1)
                w.pop()
    edges0=edges(BLOCKS[k])
    walk(0,(1<<2048)-1,0)
    print('profiles',k,len(out))
    return out
def start(BC,weight):
    E=[{0,11,12},{1,13,14},{4,12,13},{13,15,0}]
    ports=[0,1,4,12,14,11,13,15]
    S=[{x for i,x in enumerate(ports) if m>>i&1} for m in range(256)]
    W=[2*len(s)-weight*len(s&{1,11,15}) for s in S]
    out=defaultdict(list)
    for q in product(*[[None,*e] for e in E]):
        d=sum(x is not None for x in q)
        opts=[(m&7,(m>>3)&3,W[m]) for m,s in enumerate(S) if all(s&(e-{x}) for x,e in zip(q,E))]
        for (r,C),freq in BC.items():
            if r+d>LO:continue
            P=[999]*4
            for i,j,w in opts:
                P[j]=min(P[j],w+2*C[i])
            out[d+r,tuple(P)].append((freq,tuple((54+i,x) for i,x in enumerate(q) if x!=None)))
    return out
def step(F,B):
    out=defaultdict(list)
    for (r,C),v in F.items():
        for (s,T),w in B.items():
            if r+s>LO:continue
            P=tuple(min(C[i]+2*T[i+4*j] for i in range(4))+2*j.bit_count() for j in range(4))
            out[r+s,P].append((v,w))
    return out

base=[tuple(range(11)),(12,14,*range(16,25))]+[(v,v+1,*range(v+9,v+18)) for v in (16,25,34,43)]
blocks=[6]+[10]*5
extra=[{0,11,12},{1,13,14},{4,12,13},{13,15,0}]
E=[{b[j] for j in e} for b,k in zip(base,blocks) for e in edges(BLOCKS[k])]+extra
def each(D,k):
    if k==0:
        for L,c in D:
            for q in L:yield q+c
    else:
        for vs,ws in D:
            for q in each(vs,k-1):
                for w in ws:yield q+tuple((9*k+i,base[k][x]) for i,x in w)

def critical(B0,B,weight):
    F=start(B0,weight)
    for z in range(5):F=step(F,B)
    res=[]
    for (r,P),D in F.items():
        if r<=(6 if weight else 5) and min(P)>=54-weight:
            res.extend(each(D,5))
    assert all(len(set(i for i,x in q))==len(q) and all(x in E[i] for i,x in q) for q in res)
    assert len(set(tuple(sorted(q)) for q in res))==len(res)
    return res

# Twice the marked cost. For each edge mask compute the optimum and the
# union of the supports of ALL optimal choices. Empty slots mean deleted edges.
W=[1 if x in {1,11,15} else 2 for x in range(61)]
def solve(L,marked=True):
    # highest edge first
    L=L[-4:]+L[:-4]
    I=[0]*61
    full=0
    for j,e in enumerate(L):
        if e: full|=1<<j
        for x in e:I[x]|=1<<j
    @lru_cache(None)
    def dp(M):
        if not M:return 0,0
        v,A=999,0
        for x in L[M.bit_length()-1]:
            a,m=dp(M&~I[x])
            a+=W[x] if marked else 2
            if a<=v:
                if a<v:v,A=a,0
                A|=m|(1<<x)
        return v,A
    r=dp(full)
    dp.cache_clear()
    return r
def poss(q,marked):
    L=E.copy()
    for i,x in q:L[i]=E[i]-{x}
    P=[]
    for i,x in q:
        v,A=solve(L[:i]+[set()]+L[i+1:],marked)
        if v>=54-marked:
            P.append(list(set(range(61))-E[i]))
            continue
        P.append([y for y in range(61) if y not in E[i] and not A>>y&1])
        if not P[-1]:return []
    return P

def search(q,P,marked):
    L=E.copy()
    for i,x in q:L[i]=E[i]-{x}
    def dfs(d):
        if d==len(q):
            yield L.copy()
            return
        p=order[d]
        i=q[p][0]
        old=L[i]
        for v in P[p]:
            L[i]=old|{v}
            if solve(L,marked)[0]>=54-marked:
                yield from dfs(d+1)
        L[i]=old
    order=sorted(range(len(q)),key=lambda i:len(P[i]))
    yield from dfs(0)


def global_test():
    assert len(E)==58 and len(set.union(*E))==61 and solve(E)[0]==51
    BC=block(6,(0,1,4))
    B=block(10,(0,1,2,3))
    print('patterns through six edits',sum(comb(58,j)*3**j for j in range(7)))
    U=critical(BC,B,0)
    assert Counter(map(len,U))=={4:55,5:9413}
    R=critical(BC,B,1)
    assert Counter(map(len,R))=={5:17,6:4213}
    print('ordinary through five',Counter(map(len,U)),'marked through six',Counter(map(len,R)))
    for R0,marked,expected in [(U,False,({5:51},1102)), (R,True,({6:160},17919))]:
        X=[]
        for q in R0:
            P=poss(q,marked)
            if P:X.append((q,P))
        count=sum(prod(map(len,P)) for q,P in X)
        hist=Counter(len(q) for q,P in X)
        print('marked=',marked,'after single-edge tests',hist,'possible fillings',count)
        assert (hist,count)==expected
        for q,P in X:
            assert next(search(q,P,marked),None) is None
    print('remaining replacements 0')

if __name__=='__main__':
    params()
    H=[check_block(i,a) for i,a in enumerate(BLOCKS)]
    print('total',tuple(map(sum,zip(*H))))
    assert all(h[:2]==(0,0) for h in H)
    assert [i for i,h in enumerate(H) if h[2]]==[2,7,8,9]
    assert H[6][2]==H[10][2]==0
    assert all(h[3]>0 for h in H)
    global_test()
    print('CHECKS PASSED')
