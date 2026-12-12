"""Erdos #757. Draft 13, compact search for Section 6. Python 3.10+, no -O."""
from itertools import combinations as choose, permutations, product
from collections import Counter
from functools import cache

P=((1,2),(3,4),(5,6))
STAR=tuple((0,*p) for p in P)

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

def needs(E):
    # Every vertex exposed so far is good (5.3). Only inspect 0,...,6.
    d=Counter(sum(E,()))
    known=pairs(E)
    Q=set()
    for x in range(7):
        if d[x]<3:continue
        arms=[tuple(i for i in e if i!=x) for e in E if x in e]
        for t in product(*arms):
            options=set(choose(sorted(t),2))
            if options & known:continue
            fresh=[p for p in options if all(d[i]<3 for i in p)]
            if not fresh:return None
            if len(fresh)==1:Q.add(fresh[0])
    return Q

def certificate(E):
    assert len(E)>=4 and len(pairs(E))==3*len(E)
    d=Counter(sum(E,()))
    assert max(d.values())<=3
    ext=[x for x in d if d[x]<3]
    k=len(ext)//3
    base=3*(len(E)+len(d)-len(ext))+1-k
    @cache
    def cover(F):
        if not F:return 0
        return 1+min(cover(tuple(e for e in F if i not in e)) for i in F[0])
    need=13*cover(E)
    if base>=need:return 'raw'
    q=sum(13*cover(tuple(e for e in E if x not in e))<=base for x in ext)
    if base+(0,5,7,8)[min(q,3)]>=need:return 'forced'+str(min(q,3))

def classify(E):
    for i in range(-1,len(E)):
        F=E if i<0 else E[:i]+E[i+1:]
        a=certificate(F)
        if a:return ('all_' if i<0 else 'sub_')+a
    raise AssertionError(E)

def main():
    if not __debug__:raise RuntimeError('Run without -O')
    forms=list(traces())
    total=Counter()
    for i,t in enumerate(forms):
        tt=[e for e in t if len(e)>1]
        d=Counter()
        for E in completions(tt):
            if not sparse(E):continue
            d['base']+=1
            Q=needs(E)
            if Q is None:continue
            d['viable']+=1
            for H in attach(E,Q):
                if not sparse(H) or needs(H) is None:continue
                d['attached']+=1
                d[classify(H)]+=1
        print(i,' '.join(''.join(map(str,e)) for e in tt),dict(d))
        total.update(d)
    print('trace representatives',len(forms),dict(total))
    assert len(forms)==22
    assert total==Counter(base=140, viable=52, attached=63, all_raw=25,
                          all_forced3=32, sub_forced1=2, sub_forced2=1, sub_forced3=3)
    print('PASS')

if __name__=='__main__':main()
