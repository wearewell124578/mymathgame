"""Erdos #757, draft 11. Python 3.10+, without -O. Standard library only.
All arithmetic is exact. The search marks up to six neighbors. Vertices are numbered locally, starting at zero.
"""
from itertools import combinations as choose, permutations, product
from collections import Counter
from functools import cache

T,A,B,W=309,72,71,22
S=T-A-3*B
L=A+W
U=A+B-W
D=T-A-B
R=set(range(7))
P=((1,2),(3,4),(5,6))
STAR=tuple((0,*p) for p in P)

def bounds():
    assert 3*A+B+W==T and 3*S==A and S+W==2*(T-2*A-2*B)
    assert (S,L,U,D,A+B+S+W)==(24,94,121,166,189)
    assert 15*A==3*T+153 and 15*B==4*T-171 and 15*W==2*T-288
    assert B-2*W>S>W and S+W<B-W and S+3*W-B<S
    assert 2*S+2*W<L and 2*S+W<A
    assert T-A-W-5*(B-W)<0
    for d in (3,4,5):
        for i in range(2*d+1):
            for k in range(2*d-i+1):
                for h in range(k+1):
                    if 2*k-h+i>2*d or (k==0 and i<2*d):continue
                    cap=T-A-d*B-i*A+(k-1)*W+(S if d==3 else 0)
                    if cap>h*L:
                        assert not i and not h and (k==d or (d==3 and k in (1,2)))
    h2=S+T-A-2*B
    assert h2==119 and h2<U and h2+W<min(A+W+2*(B-2*W),U+W)
    assert h2+4*W<2*U and h2+2*W<=D and h2+W<2*A
    assert 3*A+3*B-T-2*W>S+W and S+W+A+2*B<T
    assert A+2*B-2*W+S>A+B+S+W
    assert (A+B+S+W)-(A+2*B)+3*W<L
    for i in range(1,7):
        for k in range(8-i):
            if 3*S-i*A+(k-1)*W>0:
                assert (i==1 and k in (2,3,4,5,6)) or (i==2 and k==5)
    assert 4*W<=L and 2*W<min(S+W,2*T-3*A-4*B)
    assert 5*A+6*B-3*W>=2*T
    assert min(5*A+6*B-W+2*L,5*A+6*B+D)>=3*T
    assert 4*A+5*B-W>=2*T and 4*A+5*B-2*W+L>=2*T
    assert 4*A+5*B-2*W>=T
    assert D-A-2*B+2*W<0 and D-A-2*B+3*W<L
    assert D-2*A-B<0 and D-A-B<S and D-A-B+W<L
    assert 2*U>D==2*A+W and T>D
    gap=3*T-4*A-6*B
    assert 4*A+6*B-W>=2*T and gap<min(2*A+B,T-B)
    assert 309-288>0 and 2*171==18*19
    assert 171*2-288-18*(7*2-11)==0 and 171-18*7==45
    assert 166*54-29*309==3 and 2*B-W==120 and T-A-B==166
    assert 3*A+3*B-T-2*W==76 and 2*T-3*A-4*B==118
    assert 5*A+6*B-3*W==720 and 5*A+6*B+D==952
    assert 4*A+6*B==714 and 4*A+5*B-W==621
    assert gap==213 and 2*A+B==215 and T-B==238
    assert 10*(A+B)+U>=5*T and 10*(A+B)>=4*T
    short=4*T-6*A-9*B
    assert short==D-1 and short+W<A+B+S+W
    assert short+W-D<S and short+W<2*U
    assert 5*T-9*A-10*B==short+W
    print("integer bounds OK")

def check_extra():
    # Section 8. Verify the two cases of the nine-edge test.
    for same in (False,True):
        o,a=(0,8) if same else (5,4)
        E=((0,1,2),(1,3,10),(2,3,13),(2,12,14),(7,8,14),
           (7,13,15),(1,13,14),(0,3,a),(o,6,7))
        assert excluded(E,{0,1,2,3,a,o,6,7,8,13,14})
    print("additional exclusions 2",flush=True)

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

def partitions(X,live):
    # Choose the block of the last element.
    if not X:
        yield ()
        return
    x=X[-1]
    rest=X[:-1]
    if x not in live:
        for p in partitions(rest,live):
            yield p+((x,),)
    for count in range(2,len(X)):
        for group in choose(rest,count):
            left=tuple(t for t in rest if t not in group)
            if 0<len(left)<3 and not live.isdisjoint(left):
                continue
            for p in partitions(left,live):
                yield p+(group+(x,),)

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

def allowed(E,M):
    # M=B1 neighbors, deep=R-M
    bad=set(sum(E,()))-set(a for e in E if not (R-M).isdisjoint(e) for a in e)
    if any(all(not (x in e and not bad.isdisjoint(e)) for e in E) for x in M): return None
    return bad

def needs(E,bad):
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
            if not bad.isdisjoint(t) or options & known:
                continue
            fresh=[p for p in options if all(deg[v]<3 for v in p)]
            assert len(fresh)<=1
            if not fresh:return None
            need.add(fresh[0])
    return need
def excluded(E,good):
    # "good" contains only certified degree-three vertices.
    assert len(E)>=4
    d=Counter(sum(E,()))
    ext=tuple(x for x in d if d[x]<3)
    base=A*(len(d)-len(ext))+B*len(E)
    masks=tuple(sum(1<<x for x in e) for e in E)
    @cache
    def opt(left):
        if not left:return 0
        pivot=left[0]
        return 1+min(opt(tuple(m for m in left if not m>>j&1))
                     for j in range(pivot.bit_length()) if pivot>>j&1)
    @cache
    def val(free):
        return T*opt(tuple(m for m in masks if not m&free))
    t=val(0)
    if base-(len(ext)-1)*W>=t:return True
    if len(ext)>9:return False  # just skip this attempt
    # The edge-separation lemma gives degree >=2 and at least
    # three contacts for each real residual component.
    live=set(good)
    live.update(x for x in d if d[x]==1)
    for blocks in partitions(ext,live):
        virt={g[0] for g in blocks if len(g)==1}
        if not virt.isdisjoint(live):continue
        real=[g for g in blocks if len(g)>1]
        cost=base-(len(blocks)-1)*W+len(virt)*L
        if cost>=t:continue
        # bits marks blocks that have some unavailable vertex.
        for bits in range(1<<len(real)):
            init=cost+bits.bit_count()*U
            if init>=t:continue
            bad={x for x in ext if val(1<<x)<=init}
            light=[g for j,g in enumerate(real) if not (bits>>j)&1]
            if any(not bad.isdisjoint(g) for g in light):continue
            bound=init
            for j,g in enumerate(real):
                if (bits>>j)&1:
                    q=len(bad.intersection(g))
                    if q>=3:bound+=A+B+S+W-U
                    elif q==2:bound+=D-U
            if bound>=t:continue
            if any(bound>=val(1<<x) for b in light for x in b):continue
            if any(bound>=val((1<<x)+(1<<y)) for b,c in choose(light,2)
                   for x in b for y in c):continue
            return False
    return True

def check_rectangle():
    # Corners 2 and 4 are deep, forcing both adjacencies.
    hist=Counter()
    for c in (6,8):
        E=((0,1,2),(0,3,4),(1,3,5),(1,4,6),(2,3,c),(2,4,7))
        need={normalize((6,7)),normalize((7,c))}
        for H in attach(E,need):
            if sparse(H):
                hist[c]+=1
                assert excluded(H,{0,1,2,3,4,6,7,c}),H
    print("rectangle",dict(hist),flush=True)
    assert hist=={6:1,8:6}

def tests(H):
    for p in [(),(7,8),(7,8,11,12,13,14),(9,10),(7,),(8,),(9,),
              (10,),(5,),(11,),(12,),tuple(range(7,len(H)))]:
        if not p or max(p)<len(H):
            yield tuple(e for j,e in enumerate(H) if j not in p)

def hood(H,x):
    return set().union(*(e for e in H if x in e))-{x}

def inner(H,x):
    N=hood(H,x)
    return [e for e in H if N.issuperset(e)]

def secondary(M,H,stats):
    # With an inner edge (and rho < 6), try one further round.
    # Two full triples with only good covertices force a good center:
    # Section 3 and Section 6.2 (independent of the search).
    base=set(sum(H,()))-allowed(H,M)
    good=base|{x for x in set(sum(H,()))-base
               if sum(x in e and set(e)-{x}<=base for e in H)>=2}
    if any(hood(H,y)<=good for y in M):
        stats["relabel"]+=1
        return
    for drop in [(8,10),(8,11),(7,9),(7,10,11),(10,11)]:
        F=tuple(e for i,e in enumerate(H) if i not in drop)
        if excluded(F,good):
            stats["extra"]+=1
            return
    raise AssertionError((M,H,good))

def record(M,H,stats):
    assert len(M)<6
    if inner(H,0):
        secondary(M,H,stats)
    else:
        # A deep neighbor with a known inner edge contradicts the
        # result of all the inner-edge cases taken together.
        assert len(M) in (4,5)
        assert any(inner(H,x) for x in set(range(1,7))-M)
        stats["reroot"]+=1

def fork(tr):
    return tuple(e for e in tr if len(e)>1)==((1,3),(2,3),(4,5),(4,6))

def search(forms,r):
    stats=Counter()
    for tr in forms:
        if rectangle(tr) or (r==6 and fork(tr)):continue
        marks=[set(M) for M in choose(range(1,7),r)
               if all(any(x in e and len(e)<3 and set(e)<=set(M) for e in tr) for x in M)]
        if not marks:continue
        for E in completions(tr):
            if len(set(sum(E,())))<len(E)+2:continue
            for M in marks:
                bad=allowed(E,M)
                if bad is None:continue
                stats["potential"]+=1
                need=needs(E,bad)
                if need is None:continue
                stats["viable"]+=1
                for H in attach(E,need):
                    bad=allowed(H,M)
                    if bad is None or not sparse(H) or needs(H,bad) is None:continue
                    stats["attached"]+=1
                    # Only vertices adjacent to a known deep vertex are
                    # certified good. New external labels are unrestricted.
                    good=set(sum(H,()))-bad
                    for F in tests(H):
                        if excluded(F,good):
                            stats["direct" if F==H else "sub"]+=1
                            break
                    else:record(M,H,stats)
    print("rho",r,dict(stats),flush=True)
    return stats


def main():
    if not __debug__:raise RuntimeError("Run without -O")
    bounds()
    forms=list(traces())
    print("traces",len(forms))
    assert len(forms)==22 and sum(map(rectangle,forms))==1
    check_rectangle()
    check_extra()
    assert sum(map(fork,forms))==1
    result=[search(forms,r) for r in range(7)]
    count=9+sum(c["direct"]+c["sub"]+c["extra"] for c in result)
    expected=[
      (29885,402,91,85,6,{}),
      (55499,926,452,395,57,{}),
      (102692,2215,466,368,98,{}),
      (150881,3870,1323,1277,35,{'relabel':9,'extra':2}),
      (173230,6847,4345,3926,351,{'relabel':13,'extra':17,'reroot':38}),
      (131393,15805,21197,20328,493,{'relabel':34,'extra':54,'reroot':288}),
      (4680,4493,4343,3516,827,{})]
    for h,(a,b,c,d,e,extra) in zip(result,expected,strict=True):
        assert h==Counter(potential=a,viable=b,attached=c,direct=d,sub=e,**extra)
        assert c==d+e+sum(extra.values())
    assert count==31844
    print("confirmed",count)
    print("PASS")

if __name__=="__main__":main()
