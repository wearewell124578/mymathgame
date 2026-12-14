"""Independent audit of Erdos 757, draft 30. Run without -O, Python 3.10+.
Uses exact integers, a suffix recursion and a forward scan of the edges.
Does not import check757_v30.
"""
from itertools import combinations,product
from functools import lru_cache
from collections import defaultdict, Counter
from math import prod,comb
if not __debug__:raise SystemExit("Assertions required.")
# Data transposed: column i is the ordered point set of B_i.
data=(
    (143,119,228,242,194,230,0,240,19,51,0,0,246,258,0),
    (0,0,107,81,75,77,192,95,282,190,200,172,107,95,192),
    (226,208,0,114,0,54,65,0,58,30,97,59,54,48,97),
    (166,178,48,60,72,0,89,36,64,0,88,80,0,0,73),
    (124,76,124,94,94,74,42,88,38,74,106,38,106,94,90),
    (162,162,136,136,112,108,41,104,24,56,125,37,128,140,83),
    (62,152,112,52,76,40,43,72,52,92,87,39,80,104,101),
    (106,148,96,104,80,64,61,44,48,52,53,19,176,176,45),
    (114,116,68,168,144,152,21,164,0,28,153,105,108,96,141),
    (98,156,176,68,56,80,117,100,104,60,89,55,88,52,121),
    (134,134,90,0,66,96,80,102,160,132,121,71,84,114,112),
)
B=list(zip(*data))
def triples(A):
    assert len(set(A))==len(A)
    D={a*2:j for j,a in enumerate(A)}
    seen=set()
    T=[]
    for a,b in combinations(range(len(A)),2):
        v=A[a]+A[b]
        assert v not in seen
        seen.add(v)
        if v in D:T.append((a,D[v],b))
    assert all(len(set(e)&set(f))<=1 for e,f in combinations(T,2))
    return T

def check_small():
    total=Counter()
    for k,A in enumerate(B):
        E=triples(A)
        assert len(E)==9
        L=set(range(11))-{e[1] for e in E}
        assert len(L)==2 and L!={2,3}
        profiles={}
        subsets=[]
        for m in range(2048):
            if not all(any(m>>v&1 for v in e) for e in E):continue
            a,b=m%16,m>>4
            profiles[a]=min(profiles.get(a,50),b.bit_count())
            if m.bit_count()==4:subsets.append(m)
            assert m.bit_count()>=4
        assert len(profiles)==16
        for a,v in profiles.items():
            expect=[4,4,4,3,3,3,3,2,3,3,3,2,3,3,3,2][a]
            if a==3 and k in (3,4,10,11,12,13):expect+=1
            assert v==expect
        for v in L-{0,1,2,3}:
            assert L.isdisjoint([2,3]) and any(m>>v&1 and m&12 for m in subsets)
        # Keep only a count of the surviving 4-covers after each choice.
        states={(0,tuple(subsets)):1}
        for e in E:
            nxt=defaultdict(int)
            for (j,T),count in states.items():
                nxt[j,T]+=count
                for v in e:
                    mask=sum(1<<x for x in e if x!=v)
                    nxt[j+1,tuple(m for m in T if m&mask)]+=count
            states=nxt
        assert sum(states.values())==4**9
        for j in range(10):total[j]+=states.get((j,()),0)
        if k in (6,10):assert all((j,()) not in states for j in (0,1,2))
    row=[total[i] for i in range(10)]
    print('local failure counts',row)
    assert row==[0,0,4,183,3865,33217,135618,287380,308681,133860]
    pts=[]
    for u in range(3,66):
        for t in range(0,31):
            D=4*u-9*t
            if D not in (0,1,4,5):continue
            for r in range(min(u-3,57)+1):
                P=13*u+9*r-48*t
                assert P<=(13 if D<2 else 35)
                if P>=(9 if D<2 else 31):pts.append((u,r,D,P))
    assert pts==[(52,49,1,13),(53,50,5,35),(54,51,0,9),(55,52,4,31),(61,57,1,10)]

def actual():
    A=[0,1536,520,712,336,328,344,488,168,936,640,80008,40004,20170,10853,-20170]
    blocks=[list(range(11))]
    a,b=12,14
    for _ in range(5):
        n=len(A)
        blocks.append([a,b]+list(range(n,n+9)))
        add=[200*A[a]+z*(A[b]-A[a]) for z in B[10][2:]]
        A=[v*200 for v in A]+add
        a,b=n,n+1
    T=triples(A)
    assert len(T)==58 and set(range(len(A)))-{e[1] for e in T}=={1,11,15}
    H={tuple(sorted(e)) for e in T}
    sets=[]
    for b in blocks:
        F={tuple(sorted(b[i] for i in e)) for e in triples(B[6 if b==blocks[0] else 10])}
        assert len(F)==9 and F<=H
        H-=F
        sets.append(sorted(F))
    assert H=={(0,11,12),(1,13,14),(4,12,13),(0,13,15)}
    return sets,blocks,sorted(H)
sets,blocks,cap=actual()
MAX=6
@lru_cache(None)
def hit(F):
    if not F:return 0
    s=F[0]
    if not s:return 100
    return 1+min(hit(tuple(g for g in F[1:] if g>>i&1==0))
                 for i in range(s.bit_length()) if s>>i&1)
def matrix(K,ports):
    # Private vertices are solved by a hitting-set recursion.
    E=[tuple(sorted(e)) for e in triples(B[K])]
    M=defaultdict(list)
    full=sum(1<<v for v in ports)
    picked=[sum(1<<v for j,v in enumerate(ports) if m>>j&1) for m in range(1<<len(ports))]
    options=[]
    for e in E:
        mask=sum(1<<v for v in e)
        options.append([(mask,None)]+[(mask^(1<<v),(e,v)) for v in e])
    for q in product(*options):
        loc=tuple(z for _,z in q if z is not None)
        if len(loc)>MAX:continue
        vals=tuple(hit(tuple(m&~full for m,_ in q if not m&s)) for s in picked)
        M[len(loc),vals].append(loc)
    assert sum(map(len,M.values()))==sum(comb(9,i)*3**i for i in range(MAX+1))
    hit.cache_clear()
    return M
def suffix(M):
    # Suffix cost excludes its two inputs. Store paths even at equal price.
    F={(0,(0,0,0,0)):None}
    for j in range(5,0,-1):
        G=defaultdict(list)
        for (r,C),prev in F.items():
            for (s,H),here in M.items():
                if r+s>MAX:continue
                # Bit 0,1 of the profile denote the OUTPUTS in this audit.
                L=tuple(min(H[o+i*4]+o.bit_count()+C[o] for o in range(4)) for i in range(4))
                G[r+s,L].append((here,prev))
        F=G
    return F
def paths(G,j):
    if G is None:
        yield ()
        return
    b=blocks[j]
    for here,prev in G:
        for q in here:
            L=tuple((tuple(sorted(b[x] for x in e)),b[v]) for e,v in q)
            for p in paths(prev,j+1):yield L+p
def patterns(marked,N,F):
    lim=6 if marked else 5
    ports=[0,1,4,12,14,11,13,15]
    subsets=[{v for i,v in enumerate(ports) if m>>i&1} for m in range(256)]
    w=[len(s)*2-(len(s&{1,11,15}) if marked else 0) for s in subsets]
    # Compress the cap before combining with either side.
    capcost=defaultdict(list)
    for edits in product(*[(None,)+e for e in cap]):
        q=tuple((e,x) for e,x in zip(cap,edits) if x!=None)
        A=[200]*32
        for m,s in enumerate(subsets):
            if all(any(y!=x and y in s for y in e) for e,x in zip(cap,edits)):
                A[m%32]=min(A[m%32],w[m])
        capcost[len(q),tuple(A)].append(q)
    for (d,A),opt in capcost.items():
        for (r,X),v in N.items():
            if d+r>lim:continue
            base=tuple(min(A[8*i+j]+2*X[j] for j in range(8)) for i in range(4))
            for (s,Z),G in F.items():
                if d+r+s>lim:continue
                if min(base[i]+2*Z[i] for i in range(4))<54-marked:continue
                for p in paths(G,1):
                    for a,b in product(opt,v):yield tuple(sorted(p+a+b))
all_edges=sets[0]+cap+sum(sets[1:],[])
def scan(H,marked=True):
    # Process edges in geometric order, keeping only future coverage.
    # Output is twice the optimal price and a union of optimal supports.
    inc=[0]*61
    for j,e in enumerate(H):
        for v in e:inc[v]|=1<<j
    F={0:(0,0)}
    for i,e in enumerate(H):
        bit=1<<i
        P=[(inc[x]&-2*bit,1 if marked and x in (1,11,15) else 2,1<<x) for x in e]
        G={}
        for m,(c,t) in F.items():
            options=[(0,0,0)] if m&bit else P
            for add,w,x in options:
                a=(m&-2*bit)|add
                z=c+w
                if a not in G or G[a][0]>z:G[a]=(z,t|x)
                elif G[a][0]==z:G[a]=(z,G[a][1]|t|x)
        F=G
    return F[0]
def resolve(q,marked):
    lossy={e:v for e,v in q}
    H=[tuple(x for x in e if x!=lossy.get(e)) for e in all_edges]
    candidates=[]
    for e,x in reversed(q):
        i=all_edges.index(e)
        val,bits=scan(H[:i]+H[i+1:],marked)
        choices=[v for v in range(61) if v not in e and (val>=54-marked or not bits>>v&1)]
        if not choices:return 0
        candidates.append((len(choices),i,choices))
    candidates.sort()
    def verify(j):
        assert j<len(q),'surviving filling'
        _,i,S=candidates[j]
        edge=H[i]
        for x in S:
            H[i]=edge+(x,)
            if scan(H,marked)[0]>=54-marked:verify(j+1)
        H[i]=edge
    verify(0)
    return prod(n for n,_,_ in candidates)

if __name__=='__main__':
    check_small()
    assert scan(all_edges)[0]==51
    N=matrix(6,[0,1,4])
    F=suffix(matrix(10,[2,3,0,1]))
    assert scan(all_edges,False)[0]==52
    for marked,threshold,passed,nfill in [
        (True,{5:17,6:4213},{6:160},17919),
        (False,{4:55,5:9413},{5:51},1102)]:
        D=list(patterns(marked,N,F))
        assert len(set(D))==len(D)
        print('marked=',marked,'suffix counts',Counter(map(len,D)),flush=True)
        assert Counter(map(len,D))==threshold
        C=[(len(q),resolve(q,marked)) for q in D]
        print('remaining',Counter(i for i,n in C if n),sum(n for i,n in C))
        assert Counter(i for i,n in C if n)==passed and sum(n for i,n in C)==nfill
    print('CHECKS PASSED')
