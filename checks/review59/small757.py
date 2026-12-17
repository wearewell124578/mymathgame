"""Small systems crosscheck, Drafts 59R and 60R.
A point is coded by the bit mask of its incident edges. An edge is
therefore a bit column. Isomorphisms are permutations of the columns.
Only the Python standard library is required.
"""
from itertools import combinations
from collections import Counter
from functools import lru_cache

def bits(x):
    while x:
        b=x&-x
        yield b
        x^=b

def canonical(P,m):
    # Permutation-invariant equitable refinement, then individualize
    # every choice in the first unresolved cell. Equal terminal encodings
    # give an explicit isomorphism, so no nonisomorphic records coalesce.
    I=tuple(1<<j for j in range(m))
    V={b:tuple(p for p in P if p&b) for b in I}
    def step(parts):
        while True:
            out=[]
            for mask in parts:
                if mask&(mask-1)==0:
                    out.append(mask)
                    continue
                groups={}
                for b in bits(mask):
                    sig=tuple(sorted(tuple((p&c).bit_count() for c in parts) for p in V[b]))
                    groups[sig]=groups.get(sig,0)|b
                out.extend(groups[k] for k in sorted(groups))
            if len(out)==len(parts):break
            parts=out
        if len(parts)==m:
            M=dict(zip(parts,I))
            return tuple(sorted(sum(M[b] for b in bits(p)) for p in P))
        j=min((k for k in range(len(parts)) if parts[k].bit_count()>1),
              key=lambda k:(parts[k].bit_count(),k))
        return min(step(parts[:j]+[b,parts[j]^b]+parts[j+1:]) for b in bits(parts[j]))
    return step([(1<<m)-1])

def children(P,m):
    t=1<<m
    V=sorted(set(x for x in P if x.bit_count()<3))
    for size in range(1,4):
        for B in combinations(V,size):
            if any(a&b for a,b in combinations(B,2)):continue
            Q=list(P)
            for x in B:Q.remove(x)
            yield tuple(sorted(Q+[x|t for x in B]+[t]*(3-size)))

def pattern(s):
    v=set(s)-{' '}
    return canonical([sum(1<<i for i,e in enumerate(s.split()) if x in e) for x in v],len(s.split()))

F=pattern("012 034 056 135 246")
K={pattern("134 235 367 468 479 589"),pattern("134 235 367 468 569 789")}
assert len(K)==2

def examine(P,m):
    U=(1<<m)-1
    @lru_cache(None)
    def tau(mask):
        if mask==0:return 0
        b=mask&-mask
        return 1+min(tau(mask&~p) for p in P if p&b)
    t=tau(U)
    if any(tau(U^b)>=t for b in bits(U)):return None
    L=[i for i,x in enumerate(P) if x.bit_count()==1]
    d2={i for i,x in enumerate(P) if x.bit_count()==2}
    assert all(tau(U^p)==t-1 for p in P)
    non=[(i,j) for i,j in combinations(range(len(P)),2) if tau(U&~(P[i]|P[j]))>t-2]
    cap=1 if non else 2
    assert not L or cap==1
    fs=[];ks=[]
    for n in (5,6):
        for B in combinations(bits(U),n):
            mask=sum(B)
            V=[p&mask for p in P if p&mask]
            if len(V)!=2*n-3:continue
            if n==5:
                if sorted(p.bit_count() for p in V)!=[2]*6+[3]:continue
            else:
                if sorted(p.bit_count() for p in V)!=[1,1]+[2]*5+[3,3]:continue
            tr={b:1<<i for i,b in enumerate(B)}
            code=canonical([sum(tr[b] for b in bits(x)) for x in V],n)
            if code==F:fs.append(mask)
            if code in K:ks.append({i for i in d2 if P[i]&mask==P[i]})
    k=min(mask.bit_count() for mask in range(U+1) if all(mask&e for e in fs))
    D=len(P)-m
    theta=20*t-5*len(P)-4*m-2*k
    if D:
        assert theta<=2*cap
        if k:assert theta<=3
        if theta==4:assert D<=2 and all(len(q)<=1 for q in ks)
        for mark in [()]+[q for q in non if not set(q)<=set(L)]:
            ignore=set(mark)|{i for i in d2 if any(x in L and P[x]&P[i] for x in mark)}
            j=max((len(q-ignore) for q in ks),default=0)
            # m <= 9. No two six-edge copies can be edge-disjoint.
            G=36*theta+12*D
            p=G-max(0,5*j-1)
            b=G-4*bool(j)
            # Perturbed weights multiplied by 40 to keep everything integral.
            g2=40*G+2*(3*t-m-k)
            p2=g2-(158+203*(j-1) if j else 0)
            b2=g2-158*bool(j)
            if cap==1:
                assert p<=84 and p2<=84*40
                if p>=71 or p2>=2820:
                    assert len(L)<=1 and (not mark or set(L)<=set(mark))
                if p>=71 and b>=76 and G>=96:assert j==5
                if p2>=2820 and b2>=3000 and g2>3360:assert j==5
            if not mark:
                if p>=136:assert G<=168
                if not k and p>=128:assert G<168
                if p2>=5140:assert g2<=6720
    else:
        assert theta<=7 if k==0 else theta<=5 if k==1 else theta<=4
        if k>=2 and theta==4:assert canonical(P,m)==pattern('012 034 056 135 246 147 257 367')
    return cap,k,len(ks)

def main(last=9):
    assert __debug__ and 1<=last<=9
    prev={(1,1,1)}
    proof={}
    for m in range(1,last+1):
        if m==1:families=prev
        else:
            families=set()
            candidates=set()
            for P in prev:candidates.update(children(P,m-1))
            for Q in candidates:
                if m==last and m>1 and any(n>1 and b.bit_count()==1 for b,n in Counter(Q).items()):continue
                families.add(canonical(Q,m))
        cnt=Counter()
        for P in families:
            ans=examine(P,m)
            if ans is None:continue
            cap,k,copies=ans
            cnt['blocks']+=1
            cnt['capacity1']+=cap==1
            cnt['with_F']+=bool(k)
            cnt['with_K']+=bool(copies)
        print(m,'representatives (last stage pruned)',len(families),dict(cnt),flush=True)
        proof[m]=cnt['blocks']
        prev=families
    print('PASS. Connected critical linear subcubic systems through',last,'edges:',sum(proof.values()))
if __name__=='__main__':main()
