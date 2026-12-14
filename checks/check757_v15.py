"""Erdos #757 draft 15. Local check on 14 vertices. Python 3.10+, no -O.
The three base diagrams use the labels of the equality proof.
No imports from the second verifier or earlier drafts.
"""
from collections import Counter
from hashlib import sha256
from itertools import combinations

A = (10,11,12)
U = ((0,1,4),(0,2,5),(1,2,3),(0,6,7),(6,8,9),(7,8,4),(7,9,5))
L = ((0,1,2),(3,4,5),(6,7,8),(0,3,6),(9,1,4),(9,2,5),(9,0,7))

def counts(edges):
    return Counter(x for e in edges for x in e)

def pairs(edges):
    return {p for e in edges for p in combinations(sorted(e),2)}

def covers(edges,size):
    for s in combinations(sorted(counts(edges)),size):
        cover = set(s)
        if all(not cover.isdisjoint(e) for e in edges):
            yield cover

def contains_F7(edges):
    for center in counts(edges):
        arms = [set(e)-{center} for e in edges if center in e]
        if len(arms)!=3:
            continue
        six = set.union(*arms)
        assert len(six)==6
        for e in edges:
            if set(e)<=six and all(set(e)&arm for arm in arms):
                if tuple(sorted(six-set(e))) in edges:
                    return True
    return False

def fans(base):
    d=counts(base)
    free=sorted(x for x in d if d[x]<3)
    assert not list(covers(base,3))
    minimum=list(covers(base,4))
    assert minimum
    mask={x:sum(1<<j for j,t in enumerate(minimum) if x in t) for x in free}
    forbidden=pairs(base)
    hit={p:mask[p[0]]|mask[p[1]] for p in combinations(free,2)
         if p not in forbidden}
    for p,q in combinations(hit,2):
        if set(p)&set(q):
            continue
        for t in free:
            if t in p+q or set(A).isdisjoint((t,)+p+q):
                continue
            if not mask[t]&hit[p]&hit[q]:
                yield (t,p,q),hit[p]&hit[q]

def arms(leaf,fan):
    t,p,q=fan
    return ((t,13,leaf),p+(leaf,),q+(leaf,))

def run(shape,w):
    base=tuple(tuple(sorted(e)) for e in shape if w not in e)+(A,)
    assert len(base)==6 and len(counts(base))==11
    options=list(fans(base))
    passed=[]
    legal=freeF7=verified=0
    for (g,m),(h,n) in combinations(options,2):
        # With center and the third leaf chosen, four pairs cannot
        # already be hit by a four-cover of the base.
        if m&n:
            continue
        E=base+arms(14,g)+arms(15,h)
        if max(counts(E).values())>3 or len(pairs(E))<36:
            continue
        legal+=1
        if contains_F7(E):
            continue
        freeF7+=1
        if next(covers(E,5),None) is not None:
            continue
        six=list(covers(E,6))
        assert six and len(counts(E))==14
        relation={p for t in six for p in combinations(sorted(t),2)}
        assert relation==set(combinations(sorted(counts(E)),2))
        verified+=len(relation)
        passed.append(tuple(sorted((g,h))))
    fingerprint=sha256(repr(sorted(passed)).encode('ascii')).hexdigest()
    return (len(options),legal,freeF7,len(passed),verified),fingerprint

def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("shape fans legal F7-free tau6 compatible-pairs sha256")
    reference={'U1':'44eaaf122af23380e55c630b354d134c695147fa47f09d4cc62b275095a13003',
               'L6':'adae0f8e47acffddfc2f517faaaedc04cf1bb177475e3d3ea8305ffaeafaba48',
               'L7':'5e212f00a7d88423c57d368146ee65c0238e5ee3613986feb523ef2ff8ac740b'}
    totals=0
    for name,shape,w in [('U1',U,1),('L6',L,6),('L7',L,7)]:
        numbers,digest=run(shape,w)
        print(name,*numbers,digest)
        assert numbers==((90,168,108,24,2184) if w==7 else (108,642,516,36,3276))
        assert digest==reference[name]
        totals+=numbers[3]
    assert totals==96
    print("PASS",totals,"cores",totals*91,"vertex pairs")

if __name__=="__main__":
    main()
