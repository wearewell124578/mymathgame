"""Erdos #757, fifth draft. Run: python check757_v5.py (Python 3.10+).
Self-contained finite part and constant checks. No external data or packages.
All inequalities are exact. Q is the common denominator of the weights.
"""
from itertools import combinations as choose, permutations, product
from collections import Counter
from functools import lru_cache

Q, A, B, C, K = 238, 780, 885, 345, 30
EPS = 1
T = 15*Q
W = C+K
S = T-A-3*B
L = A+C
D = T-A-B
P = ((1,2),(3,4),(5,6))
STAR = tuple((0,*p) for p in P)

def bounds():
    assert A+B == 7*Q-EPS and 3*A+B+C == T
    assert B>=2*W+S and L>S>0 and W>=C
    assert 15*Q-A-W-5*(B-W)<0
    assert 2*(T-A-W-4*(B-W))<min(2*L-W,2*A+W)
    assert T-A-4*B+2*W<=0
    assert 2*S+2*W<min(L,2*L-W,2*A+W)
    assert 2*S-A+W<0 and 2*S-W<0
    for d in (3,4,5):
        for i in range(2*d+1):
            for k in range(2*d-i+1):
                for h in range(k+1):
                    if 2*k-h+i>2*d:
                        continue
                    cap=T-A-d*B-i*A+(k-1)*W+(S if d==3 else 0)
                    if cap>h*L:
                        assert not i and not h and (k==d or (d==3 and k in (1,2)))
    # Section 3.1. Use the strong bound A+B-W for an unavailable point.
    assert A+B-W>L and A+W-L==K and K>0
    G=S+W+T-A-2*B
    assert G+W<=D and G+2*W<2*(A+B-W) and G-A+W<=L and G-2*A<0
    assert 3*A+3*B-T-2*W>S+W
    # Simultaneous deletion in a claw.
    for i in range(1,7):
        for k in range(8-i):
            cap = 3*S-i*A+(k-1)*W
            if cap>0:
                assert (i==1 and k in (3,4,5,6)) or (i==2 and k==5)
                if k<=5:
                    assert cap<=L
                if k==3:
                    assert cap<2*(T-2*A-2*B)
                    assert cap<2*T-3*A-4*B
    assert T-2*A-2*B>0
    # Section 4.5. A one-crossing leaf forces a cheap common block.
    cap3 = 3*S-A+2*W
    assert cap3 == W and T-2*A-2*B == Q+2*EPS
    assert cap3-(Q+2*EPS)==S and S+L < A+B-W
    assert T-2*A-B==L
    # Endpoint equalities are safe: P(H)<0, P(J)<S and (5),(6) are strict.
    assert B-2*W==S and 3*S-A+W==0
    assert G-A+W==L and G+W==D and 3*S-A+4*W==L
    for j in range(1,4):
        for arrows in range(j):
            assert 3-j==2*j-3*(j-1)<=2*j-3*arrows
    # Section 7. Replacement at a leaf and a split endpoint.
    assert S+W+S-A<0
    assert max(G-2*A+W, G-A+2*W-(A+B-W),
               G+3*W-2*(A+B-W), G+3*W-D)<L
    # The six-edge patch around a degree-two vertex.
    assert 5*A+6*B-3*W>=2*T
    assert 5*A+6*B-W+2*L>=3*T and 5*A+6*B+D>=3*T and L>W
    # Section 9: the patch on two low neighbors.
    assert 4*A+5*B-W>=2*T and 4*A+5*B-2*W+L>=2*T
    assert 4*A+5*B-2*W>=T
    # Section 8: the only small d>=3 requiring special counts.
    for d in (3,4):
        best=-1
        for l1 in range(3*d//2+1):
            l2=3*d-2*l1
            for M in range(d-2):
                for I in range(l2-M+1):
                    if d==3 and I>1: continue
                    for ii in range(l2//2+1):
                        for R in range(4*d+1):
                            if 2*I>2*M+3*R+6*ii: continue
                            if l2>2*M+2*I+4*ii+2*R: continue
                            if 6*ii+3*R>2*l1+4*l2: continue
                            twice=16*l1+30*l2+2*M+8*I-31*ii-18*R
                            best=max(best,twice//2)
        print("d",d,"counting bound",best)
        assert best<=67*d-87
    assert 50*5-15<=67*5-87 and 50<67
    assert A-3*Q==66 and B-4*Q==-67 and W-2*Q==-101
    assert 127*15==8*Q+EPS and 67*2-87==47
    for d in range(2,17):
        assert (7*(67*d-101)-4*d+2)%15==0
    print("integer bounds OK",Q)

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

def completions(trace,star=STAR,first=7):
    # Add outside vertices by restricted growth: either reuse an old
    # name or allocate exactly the next fresh name. Edges are unordered.
    def rec(j,edges,nextname,deg,used):
        if j==len(trace):
            yield edges
            return
        core=trace[j]
        holes=3-len(core)
        for tail in choose(range(first,nextname+holes),holes):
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
    yield from rec(0,star,first,Counter(),pairs(star))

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
    # Real blocks are exterior components. Each disappearing boundary
    # vertex is a separate, unavailable (heavy) virtual singleton.
    # This costs L-W <= A, a valid relaxation.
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

def sparse(E):
    # A minimum-cardinality violating set has no private vertices.
    # For any nonempty linear triple system on <=5 edges, n >= m+2:
    # n>=3m-binomial(m,2) for m<=4; five edges need >=7 vertices
    # (six would require a Steiner triple system of even order).
    while E:
        degree=Counter(sum(E,()))
        if len(degree)<len(E)+2:
            return False
        reduced=tuple(e for e in E if all(degree[x]>=2 for x in e))
        if len(reduced)==len(E):
            return all(len(set(sum(F,())))>=j+2
                       for j in range(5,len(E)) for F in choose(E,j))
        E=reduced
    return True

def forced(E,exception=None):
    # Only test claw-freeness on 0,...,6, skipping the optional exception.
    deg=Counter(sum(E,()))
    known=pairs(E)
    need=set()
    for x in range(7):
        arms=[tuple(i for i in e if i!=x) for e in E if x in e]
        assert len(arms)==3
        for raw in product(*arms):
            t=normalize(raw)
            if t in E and normalize(set(sum(arms,()))-set(t)) in E:
                return None
            options=set(choose(t,2))
            if x==exception or options & known:
                continue
            fresh=[p for p in options if all(deg[v]<3 for v in p)]
            # One arm has only saturated vertices, hence at most one repair.
            assert len(fresh)<=1
            if not fresh:
                return None
            need.add(fresh[0])
    return need

def attach(E,need):
    # Add an edge realizing a required adjacency. Its third point is
    # arbitrary among old points or the next unused label.
    if not need:
        yield E
        return
    degree=Counter(sum(E,()))
    count=Counter(t for pair in need for t in pair)
    if any(count[t]>2*(3-degree[t]) for t in count):
        return
    used=pairs(E)
    a,b=min(need,key=lambda p:(-degree[p[0]]-degree[p[1]],p))
    top=max(degree)+1
    for c in range(top+1):
        if c in (a,b) or degree[c]>=3:
            continue
        e=normalize((a,b,c))
        ps=pairs((e,))
        if not ps.isdisjoint(used):
            continue
        F=E+(e,)
        if len(degree)+int(c==top)<len(F)+2:
            continue
        yield from attach(F,need-ps)

def rectangle(trace):
    # Two arms, all four connecting traces exactly of length two.
    return any(all(normalize((x,y)) in trace for x in X for y in Y)
               for X,Y in choose(P,2))

def check_rectangle():
    # The four outer labels must be distinct by sparsity and absence
    # of claws at vertices 1,...,4. See Section 5 of the proof.
    E=((0,1,2),(0,3,4),(1,3,5),(1,4,6),(2,4,7),(2,3,8))
    total=0
    for F in attach(E,{(5,6),(6,7),(7,8),(5,8)}):
        if sparse(F):
            total+=1
            assert excluded(F), ("rectangle",F)
    return total

# Section 6. All vertices of "deep" are known to lie in B_2.
def possible_claw(raw, opposite, deep, edges, known, degree):
    # Test only necessary conditions. An affirmative answer is inconclusive.
    protected=[i for i in range(3) if raw[i] in deep]
    if len(protected)>1:
        return False
    if not protected:
        return True
    i,=protected
    x,xp=raw[i],opposite[i]
    def may_meet(a,b):
        return normalize((a,b)) in known or (degree[a]<3 and degree[b]<3)
    for j in range(3):
        if i==j:
            continue
        k=3-i-j
        y,yp=raw[j],opposite[j]
        z,zp=raw[k],opposite[k]
        # Section 4.4: x' and y' lie in the block missed by z.
        if not (may_meet(x,yp) and may_meet(xp,y) and may_meet(xp,yp)):
            continue
        if normalize((xp,z)) in known or normalize((yp,z)) in known:
            continue
        # If the last point of (6d) cannot be bad, then i_x=i_y=1.
        # The third point of (6b) must be z' by Section 4.3.
        if xp in deep or yp in deep or any(xp in e and yp in e and max(e)<=4 for e in edges):
            triple=normalize((x,yp,zp))
            if triple not in edges and (max(degree[u] for u in triple)>=3
                                         or not known.isdisjoint(choose(triple,2))):
                continue
        return True
    return False

def inner_needs(E, private, deep):
    degree=Counter(sum(E,()))
    known=pairs(E)
    need=set()
    for v in range(1,5):
        arms=[tuple(u for u in e if u!=v) for e in E if v in e]
        assert len(arms)==3
        for raw in product(*arms):
            t=normalize(raw)
            opposite=tuple(sum(arm)-u for u,arm in zip(raw,arms))
            if t in E and normalize(opposite) in E:
                return None
            options=set(choose(t,2))
            if options & known:
                continue
            if v not in private and possible_claw(raw,opposite,deep,E,known,degree):
                continue
            fresh=[p for p in options if all(degree[u]<3 for u in p)]
            assert len(fresh)<=1
            if not fresh:
                return None
            need.add(fresh[0])
    return need

def layer_check():
    # Section 6.2, rectangle with the opposite two positions equal to t.
    double=((0,1,2),(0,3,4),(1,3,5),(1,4,6),(2,3,7),(2,4,5),(0,5,8))
    assert excluded(double)
    links=((1,3),(1,4),(2,3),(2,4))
    for private in ({1,2},{1,3}):
        stats=Counter()
        for j in range(1,5):
            for tr in choose(links,j):
                if private=={1,2} and len({x for x,y in tr})<2:
                    continue
                if private=={1,3} and (1,3) not in tr:
                    continue
                stats['forms']+=1
                d=Counter(sum(tr,()))
                trace=tr+tuple((i,) for i in range(1,5) for _ in range(2-d[i]))
                for E in completions(trace,STAR[:2],5):
                    stats['generated']+=1
                    V=set(sum(E,()))
                    if len(V)<len(E)+2:
                        continue
                    deep={1,2,3,4}|{a for e in E if private.intersection(e) for a in e if a}
                    top=max(V)+1
                    used=pairs(E)
                    # The good point f from the third root edge can be old
                    # or new. The bad point is new since it misses 1,...,4.
                    for f in sorted((V-deep-{0})|{top}):
                        if sum(f in e for e in E)>=3:
                            continue
                        adj={a for e in E if f in e for a in e}
                        if any(p not in used and adj.isdisjoint(p) for p in links):
                            continue
                        full=E+((0,f,max(top,f+1)),)
                        stats['choice']+=1
                        need=inner_needs(full,private,deep)
                        if need is None:
                            continue
                        stats['valid']+=1
                        for F in attach(full,need):
                            if not sparse(F):
                                continue
                            stats['attached']+=1
                            if excluded(F):
                                stats['direct']+=1
                            else:
                                sub=F[:len(E)]+F[len(E)+1:]
                                assert excluded(sub),('unresolved layer',private,F)
                                stats['sub']+=1
        print("private",sorted(private),dict(stats),flush=True)
        expected = (9,4074,3183,465,59,59,0) if 2 in private else (8,53108,53153,568,64,60,4)
        assert tuple(stats[i] for i in ('forms','generated','choice','valid','attached','direct','sub'))==expected

# Section 10. Root 0 in B2 has a unique neighbor w in B1.
def equality_check(forms):
    stats=Counter()
    for trace in forms:
        for w in sorted({e[0] for e in trace if len(e)==1}):
            if trace.count((w,))==2:
                # No remaining incidence at w can reach a different root arm.
                continue
            stats["marked"]+=1
            for E in completions(trace):
                d=Counter(sum(E,()))
                if len(d)<len(E)+2: continue
                # h, the bad neighbor of w, occurs just once.
                if not any(w in e and min(d[z] for z in e)==1 for e in E): continue
                t=next(x for e in E if w in e and 0 in e for x in e if x and x!=w)
                neighbors={x for e in E if t in e for x in e if x!=t}
                # The two common-neighbor tests need not use the same edge.
                if not any(0 not in e and w in e and (set(e)-{w})&set(range(1,7)) for e in E):
                    continue
                if not any(0 not in e and w in e and (set(e)-{w})&neighbors for e in E):
                    continue
                stats["potential"]+=1
                need=forced(E,w)
                if need is None: continue
                stats["viable"]+=1
                for H in attach(E,need):
                    dh=Counter(sum(H,()))
                    cut=[e for e in E if w in e and min(dh[z] for z in e)==1]
                    if not cut or not sparse(H): continue
                    stats["attached"]+=1
                    if any(excluded(tuple(f for f in H if f!=e)) for e in cut):
                        stats["sub"]+=1
                    else:
                        assert excluded(H), (w,H)
                        stats["direct"]+=1
    print("equality case",dict(stats),flush=True)
    assert stats==Counter(marked=33,potential=69249,viable=916,attached=27,sub=14,direct=13)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    bounds()
    forms=list(traces())
    print("trace representatives",len(forms),flush=True)
    assert len(forms)==22
    rc=check_rectangle()
    print("rectangle extensions checked",rc,flush=True)
    hist=Counter()
    special=0
    for i,trace in enumerate(forms):
        if rectangle(trace):
            special+=1
            print(i,"rectangle",flush=True)
            continue
        local=Counter()
        for E in completions(trace):
            local["generated"]+=1
            if len(set(sum(E,())))<len(E)+2:
                continue
            need=forced(E)
            if need is None or not sparse(E):
                continue
            local["viable"]+=1
            # Safe optional shortcut. For any contained subset of edges
            # passing the cover test, the whole patch is excluded.
            if i==8 and excluded(E[:7]):
                local["subpatch"]+=1
                continue
            if i not in (15,17,18) and excluded(E):
                local["direct"]+=1
                continue
            local["expand"]+=1
            for F in attach(E,need):
                if not sparse(F):
                    continue
                local["extensions"]+=1
                assert excluded(F),("unresolved",i,F)
        hist.update(local)
        print(i,dict(local),flush=True)
    print("all non-rectangle traces",dict(hist),flush=True)
    assert special==1 and rc==11
    assert hist==Counter(generated=31974,viable=397,direct=22,
                         subpatch=7,expand=368,extensions=1)
    layer_check()
    equality_check(forms)
    print("PASS")
if __name__=="__main__":
    main()
