"""Extra finite checks for 59R. Standard library. No imports from the initial verifier."""
from itertools import combinations, permutations, product
from collections import Counter
from math import comb
import json
from pathlib import Path

def supports(d):
    # First enumerate only the ten types of *shared* endpoints.
    # The four singleton multiplicities are then forced.
    shared = list(combinations(range(4), 3)) + list(combinations(range(4), 2))
    def go(i, need, sets):
        if i == len(shared):
            yield sets + tuple((v,) for v in range(4) for _ in range(need[v]))
            return
        U = shared[i]
        for b in range(min(need[v] for v in U) + 1):
            yield from go(i+1, [n-b*(v in U) for v,n in enumerate(need)], sets+(U,)*b)
    yield from go(0,[2*x for x in d],())

def split(t):
    if not t:
        yield ()
        return
    for j in range(1,len(t)):
        for tail in split(t[1:j]+t[j+1:]):
            yield ((t[0],t[j]),)+tail

def choices(col, E, adjacent, deg):
    # Build the new edge. If this is a spoke, find two *existing*
    # disjoint transversal edges. If this is a cap, complete the other cap.
    triple=frozenset(col)
    for x in triple:
        star=[e for e in E if x in e]
        if len(star)!=2:continue
        U=(star[0]|star[1]|triple)-{x}
        if len(U)!=6:continue
        if any(e<=U and U-e in E for e in E):
            return [None]
    out=[]
    for x in set.intersection(*(adjacent[t] for t in triple)):
        star=[e for e in E if x in e]
        if len(star)!=3:continue
        target=frozenset().union(*star)-triple-{x}
        if len(target)!=3 or any(deg[t]==3 for t in target):continue
        if all(not (target-{t})&adjacent[t] for t in target):
            out.append(target)
    return out

def profiles(H,W):
    # Brute force the full vertex power set, even when the deleted
    # edge would have been the sole remaining use of a vertex.
    V=sorted(frozenset().union(*H)|W)
    holes={None: {}}
    holes.update({f:{} for f in H})
    for i in range(len(V)+1):
        for S in combinations(V,i):
            A=frozenset(S)
            bad=[f for f in H if not A&f]
            if len(bad)>1:continue
            for f in bad or holes:
                holes[f].setdefault(W&A,i)
    assert len(holes[None])==4
    return [e for e in H if holes[e]==holes[None]]

def colours(d):
    c=Counter()
    for sup in supports(d):
        c['supports']+=1
        D=[tuple(4+i for i,u in enumerate(sup) if t in u) for t in range(4)]
        for pairs in product(*(split(s) for s in D)):
            if len(set().union(*pairs))!=sum(d):continue
            c['linear']+=1
            E={frozenset((t,*p)) for t in range(4) for p in pairs[t]}
            deg=Counter(x for e in E for x in e)
            adj=[set() for _ in range(4+len(sup))]
            for f in E:
                for x in f:adj[x].update(f-{x})
            opts=[]
            for tri in combinations(range(4),3):
                a=choices(tri,E,adj,deg)
                if not a:break
                opts.append(a)
            if len(opts)!=4:continue
            for caps in product(*opts):
                U=E|{f for f in caps if f is not None}
                if any(len(e&g)>1 for e,g in combinations(U,2)):continue
                if max(Counter(x for e in U for x in e).values())>3:continue
                c['joint']+=1
                assert U==E and len(deg)==10 and min(deg.values())>=2
                W=frozenset(x for x in deg if x>=4 and deg[x]==2)
                assert len(W)==2
                for x in range(4):
                    H={e for e in E if x not in e}
                    assert profiles(H,W)
                    c['Q']+=1
    print(d,dict(c),flush=True)
    return tuple(c[k] for k in ['supports','linear','joint','Q'])

def interfaces():
    # Exact two-interface variants of the criticality test (5.1, 15.3).
    for j in range(1,20):
        assert 28+141*j>84*(1+j)
        if j>1:assert 26+141*j>84*(1+j)
        if j>3:assert 65+141*j>336+84*(j-1)
        else:assert 65+141*j>84*(j+2-(j==1))
    # Section 11.4: the introduced leaf edge and the retained 056.
    for i,row in enumerate(['134 235 367 468 479 589','134 235 367 468 569 789']):
        K=[set(map(int,s)) for s in row.split()]
        d=Counter(x for e in K for x in e)
        # A boundary p, 0 degree 2 and a degree 3 in the new copy.
        only=[]
        for e in K:
            for p,t,a in permutations(e):
                if (d[p],d[t],d[a])!=(1,2,3):continue
                if any(t in f and max(d[x] for x in f)==2 for f in K):only.append((p,t,a))
        assert only==([(2,5,3)] if i==0 else [])
        # p6z present, so old 0 must also be adjacent to old 6.
        for e in K:
            for z,p,s in permutations(e):
                if (d[z],d[p],d[s])!=(1,2,3):continue
                f=next(f for f in K if p in f and f!=e)
                for t in f-{p}:
                    if d[t]==2:assert not any({s,t}<=g for g in K)
    print('interface estimates and two cases in 11.4 checked')

def examples():
    data=json.loads((Path(__file__).parent/'witness59.json').read_text(encoding='utf8'))
    assert [(row['N'],row['h']) for row in data]==[(56,32),(76,43),(96,54),(116,65),(136,76),(156,87)]
    for row in data:
        N=row['N']; A=row['points']
        assert len(A)==N and A==sorted(set(A))
        E=[list(t) for t in combinations(range(N),3) if A[t[0]]+A[t[2]]==2*A[t[1]]]
        assert E==row['progressions']
        S=[A[i] for i in row['sidon_indices']]
        assert len(S)==(11*N+24)//20==row['h']
        assert len({abs(x-y) for x,y in combinations(S,2)})==comb(len(S),2)
    print('Rebuilt all APs by triples. Six Sidon witnesses checked by positive differences.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not use -O')
    interfaces()
    examples()
    expected=[(3217,164160,6,24),(1071,18600,0,0),(415,2428,0,0),(196,369,0,0),(124,69,0,0)]
    for i,goal in enumerate(expected):
        assert colours((1,)*i+(2,)*(4-i))==goal
    print('PASS. Additional finite assertions only.')
