"""Second generator for draft 21. No imports from the primary scripts.
Choose a maximum-degree root first. Only a failure of a local test or a
potential chain block needs to be filtered for sparsity and F7.
"""
if not __debug__:
    raise SystemExit("Please enable assertions.")
from itertools import combinations as choose, permutations,product
from collections import Counter
from functools import lru_cache
def bits(e):
    return sum(1<<i for i in e)

def rooted(d):
    # The root is 10, paired leaves are (0,1), (2,3), ..., all others free.
    star=tuple((2*i,2*i+1,10) for i in range(d))
    cand=[e for e in choose(range(10),3)
          if all(not (x<2*d and x//2==y//2) for x,y in choose(e,2))]
    ms=list(map(bits,cand))
    later=[bits(j for j,z in enumerate(ms) if i<j and (m&z).bit_count()<=1)
           for i,m in enumerate(ms)]
    nbr=[bits(i for i,m in enumerate(ms) if m>>x&1) for x in range(10)]
    left=[d-1]*(2*d)+[d]*(10-2*d)
    whole=(1<<(2*d))-1
    @lru_cache(None)
    def allowed(seen):
        # Initially untouched arms follow first use, each arm's even end first.
        # Seen ends, unexposed partners on touched arms and the least fresh
        # singleton are all allowed.
        first=next((2*i for i in range(d) if not (seen&(3<<(2*i)))),2*d)
        # Several free labels can make their first appearance on one edge.
        free=next((i for i in range(2*d,10) if not (seen>>i&1)),10)
        def valid(m):
            p=(m&whole)>>first
            if (3*p)&(3*p+1) or p&0b1010101010:return False
            t=m>>free
            return not t&(t+1)
        return bits(i for i,m in enumerate(ms) if valid(m))
    def gen(seen,can,F):
        h=9-len(F)
        if h==0:
            if (seen|whole)==1023:yield F
            return
        if (1023^(seen|whole)).bit_count()>3*h or can.bit_count()<h:return
        choices=can&allowed(seen)
        while choices:
            low=choices&-choices
            choices-=low
            j=low.bit_length()-1
            e=cand[j]
            rest=can&later[j]
            for i in e:
                left[i]-=1
                if not left[i]:rest&=~nbr[i]
            yield from gen(seen|ms[j],rest,F+(e,))
            for i in e:left[i]+=1
    yield from gen(0,(1<<len(cand))-1,star)

V=range(11)
def canonical(F):
    # Degree and the sorted degrees of all neighbors determine invariant classes.
    degree=Counter(v for e in F for v in e)
    parts={}
    for i in V:
        label=(degree[i],tuple(sorted(degree[u] for e in F if i in e for u in e if i!=u)))
        parts.setdefault(label,[]).append(i)
    def forms():
        for chunks in product(*(permutations(parts[q]) for q in sorted(parts))):
            perm=sum(chunks,())
            yield tuple(sorted(tuple(sorted(perm.index(x) for x in e)) for e in F))
    return min(forms())

def admissible(F):
    sets=list(map(set,F))
    for j in range(5,9):
        if any(len(set.union(*u))<j+2 for u in choose(sets,j)):return False
    for v in V:
        for a,b,c in choose([e-{v} for e in sets if v in e],3):
            for x in product(a,b,c):
                if set(x) in sets and (a|b|c)-set(x) in sets:return False
    return True

def exists(F):
    # Integer row operations, no division. Noncenters are normalized to 0,1.
    for mid in product(*F):
        if len(set(mid))!=9:continue
        a,b=sorted(set(V)-set(mid))
        M=[[2 if j==y else -int(j in e) for j in mid+(b,)] for y,e in zip(mid,F)]
        for j in range(9):
            h=next(i for i in range(j,9) if M[i][j])
            M[j],M[h]=M[h],M[j]
            for i in range(9):
                if i!=j and M[i][j]:
                    M[i]=[x*M[j][j]-y*M[i][j] for x,y in zip(M[i],M[j])]
        # Equal diagonal magnitudes are not assumed.
        from math import prod
        d=prod(M[i][i] for i in range(9))
        z=[0,d]+[-M[i][-1]*(d//M[i][i]) for i in range(9)]
        if len(set(z))==11 and len({x+y for x,y in choose(z,2)})==55:return True
    return False

def star(F,u,adj):
    # All pairings as permutations, coarsening singleton groups two at a time.
    # Any witness for coarser groups works for every refinement.
    from itertools import permutations
    hit=[s for s in choose(V,5) if all(not set(e).isdisjoint(s) for e in F)]
    forced={tuple(sorted((x,y))) for x,y in choose(u,2) if adj[x]>>y&1}
    free=sorted(set(u)-set().union(*forced))
    options=set()
    for seq in permutations(free):
        other=tuple(sorted(tuple(sorted(seq[i:i+2])) for i in range(0,len(seq),2)))
        options.add(other)
    for other in options:
        groups=list(forced)+list(other)
        if not any(sum(not set(g).isdisjoint(s) for g in groups)>=3 for s in hit):return False
    return True

def local(F,idx):
    # Compute the complete four-cover family, then its compatibility graph by union.
    ok=-1
    for e in F:ok &= idx[e]
    if not ok:return 'bad'
    adj=[0]*11
    while ok:
        m=ok&-ok
        ok-=m
        s=m.bit_length()-1
        for x in four[s]:adj[x]|=s
    I=[x for x in V if not adj[x]]
    if len(I)>2:return 'bad'
    L=[x for x in V if adj[x]]
    for u in choose([x for x in L if adj[x].bit_count()<=6],len(L)-4):
        s=bits(u)
        if max((adj[x]&s).bit_count() for x in u)<3 and not star(F,u,adj):return 'bad'
    if len(I)<2:return 'ordinary'
    possible=set(choose(L,2))
    possible={p for p in possible if not adj[p[0]]>>p[1]&1}
    ok=False
    for k in (1,2):
        for J in choose(I,k):
            for P in choose(L,5-k):
                X=set(J+P)
                if all(any(z in X for z in e) for e in F):
                    if k==2:ok=True
                    possible.difference_update(choose(P,2))
    if not ok:return 'bad'
    if not possible:return 'ordinary'
    if len(possible)>1:return 'bad'
    O=next(iter(possible))
    deg=Counter(x for e in F for x in e)
    if [deg[x] for x in tuple(I)+O]!=[1,1,2,2]:return 'bad'
    return 'chain'

four={bits(x):x for x in choose(V,4)}
def run():
    idx={e:bits(m for m in four if m&bits(e)) for e in choose(V,3)}
    seen={}
    types=Counter()
    for d in (5,4,3):
        count=Counter()
        for F in rooted(d):
            count['generated']+=1
            case=local(F,idx)
            if case=='ordinary' or not admissible(F):continue
            G=canonical(F)
            if G not in seen:
                allowed=exists(G)
                if allowed:
                    assert case=='chain'
                    types[d]+=1
                seen[G]=allowed
            if seen[G]:count['chain']+=1
            else:count['excluded']+=1
        print('root',d,dict(count),flush=True)
    print('real chain types',dict(types),'excluded types',sum(not v for v in seen.values()))
    assert types=={3:2,4:13} and len(seen)==18
    print('crosscheck v21 PASS')

if __name__=='__main__':run()
