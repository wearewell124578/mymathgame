"""Draft 41: exact checks for the 21-point extension. Run with assertions on."""
from itertools import product, combinations
from collections import Counter
from functools import lru_cache
from check757_v41_degree4 import U,L,M,atoms
def leaf(E):return [x for x,d in deg(E).items() if d==1]
def deg(E):return Counter(sum(E,()))
def near(E,i,j):return any(i in e and j in e for e in E)
def label(E):
    f={v:i for i,v in enumerate(sorted(deg(E)))}
    return [tuple(f[x] for x in e) for e in E]
def joined(A,B):
    a=leaf(A)[0]
    c=leaf(B)[0]
    f,g=next(e for e in A if a in e),next(e for e in B if c in e)
    for u,v in product(set(f)-{a},set(g)-{c}):
        w,=set(f)-{a,u};z,=set(g)-{c,v}
        D={c:u,v:a,z:w}
        yield A+[tuple(D.get(x,x+10) for x in e) for e in B if e!=g]
def hit(pair):return sum(1<<x for x in pair)
def covers(E,k):
    edges=[hit(e) for e in E]
    return [s for s in map(hit,combinations(sorted(deg(E)),k)) if all(s&e for e in edges)]
def compatible(M,n):return [sum(1<<j for j,m in enumerate(M) if m>>i&1) for i in range(n)]
def double(E):
    E=label(E)
    M=covers(E,7)
    C=compatible(M,17)
    assert not leaf(E) and max(deg(E).values())==3 and len(E)==13 and len(M)
    D=[x for x,d in deg(E).items() if d==2]
    P=[(i,j) for i,j in combinations(D,2) if not near(E,i,j)]
    bad=[]
    for a,b in combinations(P,2):
        if set(a)&set(b):continue
        w=(C[a[0]]|C[a[1]])&(C[b[0]]|C[b[1]])
        R=[x for x in D if x not in a+b and not C[x]&w]
        if len(R)>=2:bad.append((a,b,R))
    assert not bad and len(D)==12


def eight():
    fam={((0,1,2),)}
    for j in range(2,6):
        new=set()
        for E in fam:
            D=deg(E);n=len(D)
            for s in range(1,4):
                if n+3-s>8:continue
                for S in combinations([u for u in range(n) if D[u]<3],s):
                    if any(near(E,a,b) for a,b in combinations(S,2)):continue
                    new.add(tuple(sorted(E+(S+tuple(range(n,n+3-s)),))))
        fam=new
    from itertools import permutations
    table={}
    for E in sorted(fam):
        if len(deg(E))!=8 or covers(E,2) or not covers(E,3):continue
        key=min(tuple(sorted(sum(1<<i for i,e in enumerate(F) if a in e) for a in range(8))) for F in permutations(E))
        table[key]=E
    return list(table.values())
def match(S):
    if not S:yield ();return
    a,*r=S
    for j,b in enumerate(r):
        for m in match(r[:j]+r[j+1:]):yield ((a,b),)+m
def glue8(B,E):
    b,=leaf(B)
    for v in leaf(E):
        f={v:b}
        for x in range(8):
            if x!=v:f[x]=9+len(f)
        yield B+[tuple(f[t] for t in e) for e in E]
def glue6(B):
    P=B+[(10,11,12),(13,14,11),(13,15,12)]
    D=deg(P)
    M=covers(P,6)
    for S in combinations([i for i in D if D[i]<=2],4):
        if sum(i>=10 for i in S) not in (2,3):continue
        for M0 in match(S):
            if not any(near(P,a,b) for a,b in M0):
                a,b=map(hit,M0)
                yield P+[(16,)+e for e in M0],[s for s in M if a&s and b&s]

def small_covers(E):
    # Enumerate minimal covers up to eight by branching on an uncovered edge.
    @lru_cache(None)
    def solve(F,k):
        if not F:return {0}
        if k<=0:return set()
        ans=set()
        for x in F[0]:
            rem=tuple(e for e in F if x not in e)
            ans.update(m|(1<<x) for m in solve(rem,k-1))
        return ans
    out=solve(tuple(E),8)
    solve.cache_clear()
    return sorted(out)
def tryU(E,Cnt,M):
    Cnt['base']+=1
    D=deg(E)
    assert len(D)==17 and max(D.values())<=3 and len(E)==12
    if not M:return
    unused=[v for v in D if D[v]<=2 and not any(s>>v&1 for s in M)]
    if len(unused)<4:return
    Cnt['unavail']+=1
    for S in combinations(unused,4):
        for pair in match(S):
            if any(near(E,a,b) for a,b in pair):continue
            J=E+[(17,18,19),(18,)+pair[0],(19,)+pair[1]]
            Cnt['J']+=1
            cov=small_covers(J)
            assert cov and all(s.bit_count()==8 for s in cov)
            C=compatible(cov,20)
            D=deg(J)
            slots=[x for x in D if D[x]<=2 and x!=17]
            need=hit(leaf(J))
            opts=[(hit((a,b)),C[a]|C[b]) for a,b in combinations(slots,2) if not near(J,a,b)]
            for a in slots:
                if near(J,17,a):continue
                t=hit((17,a))
                for (g1,c1),(g2,c2) in combinations(opts,2):
                    if (g1 & g2) or ((g1|g2) & t) or (need&~(g1|g2|t)):continue
                    Cnt['X']+=1
                    if (C[17]|C[a]) & c1 & c2:continue
                    Cnt['exc']+=1
                    raise AssertionError((J,t,g1,g2))

def xarms(B,E):
    G=B+[tuple(a+10 for a in e) for e in E]
    M=[m|(t<<10) for m in covers(B,4) for t in covers(E,3)]
    C=compatible(M,18)
    D=deg(G)
    T=[x for x,d in D.items() if d<3]
    assert len(M)>0
    f=hit(next(e for e in B if leaf(B)[0] in e))
    A=[]
    K=[(hit((i,j)),C[i]|C[j]) for i,j in combinations(T,2) if not near(G,i,j)]
    count=Counter()
    for (p,P),(q,Q) in combinations(K,2):
        if p&q:continue
        for i in T:
            if (p|q)>>i&1:continue
            first=lambda z: bool(z&1023)
            second=lambda z: bool(z>>10)
            if any(sum(f0(z) for z in (p,q,1<<i))<2 for f0 in (first,second)):continue
            if C[i]&P&Q:continue
            S=p|q|(1<<i)
            assert not (S & ((1<<10)-1))&~f
            A.append((i,p,q,S,P&Q))
    return len(A)
if __name__=="__main__":
    if not __debug__:raise RuntimeError('Enable assertions')
    candidates=[M,atoms['I31'],atoms['I13']]+[e for a,b in product([U,L],repeat=2) for e in joined(a,b)]
    assert len(candidates)==19
    for e in candidates:double(e)
    print("All 19 exact 17-point node tests PASS",flush=True)
    es=eight()
    assert len(es)==2
    assert all(leaf(e) for e in es)
    arms=[xarms(B,E) for B,E in product([U,L],es)]
    assert arms==[38,30,38,30]
    print("Two-good-point split at size 18:",arms,flush=True)
    rows=[]
    for B in [U,L]:
        D=Counter()
        for E,cv in glue6(B):tryU(E,D,cv)
        print("6+10",D,flush=True)
        rows.append([D[x] for x in ('base','unavail','J','X')])
        D=Counter()
        for e in es:
            for E in glue8(B,e):tryU(E,D,covers(E,6))
        print("8+10",D,flush=True)
        rows.append([D[x] for x in ('base','unavail','J','X')])
    assert rows==[[1140,30,132,1400028],[3,3,22,235208],[1140,30,132,1371600],[3,3,22,229814]]
    print("All",sum(r[-1] for r in rows),"attachments admit a cover of size at most eight")
