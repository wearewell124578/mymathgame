"""Erdos #757, draft 8. Python 3.10+, without -O. Standard library only.
All arithmetic is exact. The four search cases are the only ones used in
the discharging argument. Vertices are numbered locally, starting at zero.
"""
from itertools import combinations as choose, permutations, product
from collections import Counter
from functools import cache

T,A,B,W=293,69,67,19
S=T-A-3*B
L=A+W
U=A+B-W
D=T-A-B
R=set(range(7))
P=((1,2),(3,4),(5,6))
STAR=tuple((0,*p) for p in P)

def bounds():
    assert 3*A+B+W==T and 3*S==A and S+W==2*(T-2*A-2*B)
    assert (S,L,U,D,A+B+S+W)==(23,88,117,157,178)
    assert 15*A==3*T+156 and 15*B==4*T-167 and 15*W==2*T-301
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
    assert h2==113 and h2<U and h2+W<min(A+W+2*(B-2*W),U+W)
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
    for j in range(4):
        for t in range(4-j):
            rho=2*j+t
            if rho>=2 and j:assert rho+2*j-4>=t
    assert 2*T-301>0 and 167-165==2 and T-301+4*2==0
    for d in (2,3):
        n=max(n for n in range(1,15*d+1) if (7*n-4*d+1)%15==0)
        assert n=={2:16,3:38}[d] and T+167*d-301-11*n>=0
    assert 167*2-301-11*(7*2-11)==0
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
    if len(ext)>7:return False  # just skip this attempt
    # Singleton blocks are virtual. A degree-three vertex or a vertex
    # incident once here and neighboring a degree-three vertex survives.
    live=set(good)
    for e in E:
        if any(d[x]==3 for x in e):
            live.update(x for x in e if d[x]==1)
    for blocks in partitions(ext):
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

def record(M,H,stats):
    # These residual local shapes are used in Section 6.
    assert H[:7]==STAR+((2,3,5),(1,3,7),(4,5,8),(4,6,9))
    m=tuple(sorted(M))
    assert m in ((4,5),(1,4,5)),(M,H)
    if m in ((4,5),(1,4,5)):
        p,q=H[9][1:]
        assert H[9][0]==6 and 10<=p<q and 8 not in (p,q)
    if m==(4,5):
        assert H[7]==(1,10,11) and H[8] in ((2,7,10),(2,7,11))
        assert any(7 in e and 21-H[8][2] in e for e in H)
    stats[m]+=1

def search(forms,r):
    stats=Counter()
    for tr in forms:
        if rectangle(tr):continue
        marks=[set(M) for M in choose(range(1,7),r)
               if all(any(x in e and len(e)<3 and set(e)<=set(M) for e in tr) for x in M)]
        if r==3:marks=[M for M in marks if all(len(M.intersection(p))==1 for p in P)]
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
    result=[search(forms,r) for r in range(4)]
    assert result==[
        Counter(potential=29885,viable=402,attached=91,direct=84,sub=7),
        Counter(potential=55499,viable=926,attached=452,direct=390,sub=62),
        Counter({'potential':102692,'viable':2215,'attached':466,'direct':363,'sub':99,(4,5):4}),
        Counter({'potential':67123,'viable':1389,'attached':624,'direct':599,'sub':14,(1,4,5):11})]
    count=7+sum(c["direct"]+c["sub"] for c in result)
    print("confirmed",count)
    assert count==1625
    print("PASS")

if __name__=="__main__":main()
