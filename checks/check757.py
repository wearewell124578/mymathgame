"""Finite local certificate for the Erdős 757 draft. Python 3.10+, no packages.
Run python check757.py. All inequalities use integers scaled by Q.
The only symmetry reduction used in generation is the 48-element root group.
"""
from itertools import combinations as choose, permutations, product
from collections import Counter
from functools import lru_cache

Q = 10**10
A, B, C, K = 31*Q//10, 39*Q//10-1, 18*Q//10+1, Q//50
T = 15*Q
W = C+K
S = T-A-3*B
L = A+C
D = T-A-B
P = ((1,2),(3,4),(5,6))
STAR = tuple((0,*p) for p in P)

def bounds():
    # Degree reduction, including all components that are not light.
    assert S < B-2*W and 3*A+B+C == T
    assert T-A-6*(B-W) < 0
    for d in (3,4,5):
        for i in range(2*d+1):
            for k in range(2*d-i+1):
                for h in range(k+1):
                    if 2*k-h+i > 2*d:
                        continue
                    cap = T-A-d*B-i*A+(k-1)*W+(S if d==3 else 0)
                    if cap > h*L:
                        assert not i and not h and (k==d or (d==3 and k in (1,2)))
    one_arm = S+W-(T-2*A-2*B)
    assert one_arm+T-A-2*B+W < D
    assert one_arm+T-A-2*B+2*W < 2*L
    assert S+C+K+T-A-2*B+W < D
    assert S+C+K+T-A-2*B+2*W < 2*L
    assert 3*A+3*B-T-2*W > S+C+K
    for i in range(1,7):
        for k in range(8-i):
            cap = 3*S-i*A+(k-1)*W
            if cap>0:
                assert (i==1 and k in (3,4,5,6)) or (i==2 and k==5)
                if k<=5:
                    assert cap<L
                if k==3:
                    assert cap<2*(T-2*A-2*B)
                    assert cap<2*T-3*A-4*B
    assert 2*3*161*131071 < K
    assert K < Q//10
    print("integer bounds OK")

def normalize(e):
    return tuple(sorted(e))

def pairs(edges):
    return {p for e in edges for p in choose(e,2)}

def traces():
    # First choose the intersections of size 2 or 3 with the six neighbors.
    # Each missing incidence is then a one-element intersection.
    group = [(0,)+sum(order, ()) for block in permutations(P)
             for order in product(*[(p,p[::-1]) for p in block])]
    assert len(group)==48
    options = list(product(*P))+[e for e in choose(range(1,7),2) if e not in P]
    def rec(part,j):
        used = pairs(part)
        deg = Counter(sum(part,()))
        if all(any(p in used for p in choose(t,2)) for t in product(*P)):
            # Do not stop growing after the first claw-free trace.
            if not any(t in part and tuple(4*i+3-x for i,x in enumerate(t)) in part
                       for t in product(*P)):
                whole = part+[(i,) for i in range(1,7) for _ in range(2-deg[i])]
                def action(g):
                    return tuple(sorted(normalize(g[i] for i in e) for e in whole))
                if tuple(sorted(whole)) == min(map(action,group)):
                    yield tuple(sorted(whole,key=lambda e:(-len(e),e)))
        for pos in range(j,len(options)):
            e = options[pos]
            if any(deg[i]>=2 for i in e) or not used.isdisjoint(choose(e,2)):
                continue
            yield from rec(part+[e],pos+1)
    yield from rec([],0)

def completions(trace):
    # Add outside vertices by restricted growth: either reuse an old
    # name or allocate exactly the next fresh name. Edges are unordered.
    def rec(j,edges,nextname,deg,used):
        if j==len(trace):
            yield edges
            return
        core=trace[j]
        holes=3-len(core)
        for tail in choose(range(7,nextname+holes),holes):
            new=tuple(x for x in tail if x>=nextname)
            if new!=tuple(range(nextname,nextname+len(new))):
                continue
            if any(deg[x]>=3 for x in tail):
                continue
            e=core+tail
            ps=set(choose(e,2))
            if ps & used:
                continue
            yield from rec(j+1,edges+(e,),nextname+len(new),deg+Counter(tail),used|ps)
    yield from rec(0,STAR,7,Counter(),pairs(STAR))

def possible(edges):
    # For a saturated center, all three incident edges are visible.
    # Missing adjacency can still be supplied only between unsaturated points.
    inc={v:[] for v in sum(edges,())}
    for e in edges:
        for v in e:
            inc[v].append(tuple(x for x in e if x!=v))
    seen=pairs(edges)
    full={x for x in inc if len(inc[x])==3}
    for x in full:
        arms=inc[x]
        for raw in product(*arms):
            t=normalize(raw)
            if t in edges and normalize(set(sum(arms,()))-set(t)) in edges:
                return False
            if all(p not in seen and not full.isdisjoint(p) for p in choose(t,2)):
                return False
    return True

def signature(edges,u,v):
    # Invariant of the ordered pair and the edges incident to N[u] intersect N[v].
    # Collisions merely keep extra candidates.
    def near(i):
        return {x for e in edges if i in e for x in e}
    core=near(u)&near(v)
    F=[e for e in edges if not core.isdisjoint(e)]
    color={x:0 if x==u else 1 if x==v else 2 if x in core else 3 for e in F for x in e}
    hist=[]
    for _ in range(3):
        labels=[normalize(color[x] for x in e) for e in F]
        tags={x:(color[x],tuple(sorted(a for e,a in zip(F,labels) if x in e))) for x in color}
        hist.append(tuple(sorted(tags.values())))
        ids={s:i for i,s in enumerate(sorted(set(tags.values())))}
        color={x:ids[t] for x,t in tags.items()}
    return tuple(hist)

def trim(pool):
    available={signature(E,v,0) for E in pool for v in range(1,7)}
    return [E for E in pool if all(signature(E,0,v) in available for v in range(1,7))]

def partitions(X):
    if not X:
        yield ()
        return
    x=X[-1]
    for blocks in partitions(X[:-1]):
        yield blocks+((x,),)
        for i,b in enumerate(blocks):
            yield blocks[:i]+(b+(x,),)+blocks[i+1:]

def excluded(E):
    # H minus E has exactly one exterior component for each block
    # of a partition of the vertices not saturated in E.
    d=Counter(sum(E,()))
    ext=tuple(x for x in d if d[x]<3)
    internal=len(d)-len(ext)
    known=pairs(E)
    @lru_cache(None)
    def rest(free):
        f=set(free)
        left=[e for e in E if f.isdisjoint(e)]
        for size in range(6):
            if any(all(not set(Z).isdisjoint(e) for e in left)
                   for Z in choose(tuple(d),size)):
                return size
        return 6+len(d)  # conservative
    @lru_cache(None)
    def value(free):
        return rest(tuple(sorted(free)))
    base=A*internal+B*len(E)
    for blocks in partitions(ext):
        k=len(blocks)
        cost=base-(k-1)*W
        # Any vertex in a light component can be included at no extra cost.
        # First use no free vertices. Then enumerate which components
        # are heavy. Limit tests to at most two free choices.
        if cost>=T*value(()):
            continue
        for bits in range(1<<k):
            heavy=bits.bit_count()
            bound=cost+heavy*L
            if bound>=T*value(()):
                continue
            light=[block for j,block in enumerate(blocks) if not (bits>>j)&1]
            if any(bound>=T*value((x,)) for b in light for x in b):
                continue
            if any(bound>=T*value((x,y)) for b,c in choose(light,2)
                   for x in b for y in c):
                continue
            # A singleton free choice that would finish the proof must
            # be unavailable. Two such choices in one block, adjacent in
            # E, are nonadjacent outside E, so that block costs at least D.
            bad={x for x in ext if bound>=T*value((x,))}
            if any((bits>>j)&1 and any(normalize(p) in known for p in choose(set(b)&bad,2))
                   for j,b in enumerate(blocks)) and bound+D-L>=T*value(()):
                continue
            return False
    return True

def main():
    if not __debug__:
        raise RuntimeError("Please run without -O")
    bounds()
    forms=list(traces())
    print("root traces",len(forms),flush=True)
    pool=[E for form in forms for E in completions(form) if possible(E)]
    print("local candidates",len(pool),flush=True)
    for r in (1,2):
        pool=trim(pool)
        print("overlap",r,len(pool),flush=True)
    pool=[E for E in pool if not excluded(E)]
    print("after the cover test",len(pool),flush=True)
    for r in (3,4):
        pool=trim(pool)
        print("overlap",r,len(pool),flush=True)
    if pool:
        print("unresolved",pool[:2])
    assert not pool
    print("PASS")
if __name__=="__main__":
    main()
