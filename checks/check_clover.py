"""Exact clover-cover tests. Python >= 3.10, no dependencies."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError('Do not disable assertions')

# 0-3 are the four distinguished positions of an atom. 7 is its bridge.
ATOM = [tuple(map(int,s)) for s in ('015','236','024','134','567')]
BLOCK = [tuple(8*i+x for x in e) for i in range(3) for e in ATOM] + [(7,15,23)]
C = [c for c in combinations(range(8),3) if all(set(c)&set(e) for e in ATOM)]
CC = [tuple(x+8*i for i,t in enumerate(c) for x in t)
      for c in product(C,repeat=3) if any(7 in z for z in c)]
D = len(CC)
assert (len(C),D)==(13,866)
MASKS = [sum(1<<j for j,c in enumerate(CC) if x in c) for x in range(24)]
# For each arm choose 0,1, or 2 endpoints in this clover.
OPTIONS = [[(0,0)],[(1<<x,MASKS[x]) for x in range(24)],
           [((1<<x)|(1<<y),MASKS[x]|MASKS[y]) for x,y in combinations(range(24),2)
            if all(x not in e or y not in e for e in BLOCK)]]
REGULAR = sum(1<<x for x in range(24) if x%8<4)


@lru_cache(None)
def projections(d):
    """A table T[I] counts covers meeting every arm in I inside this clover."""
    if tuple(sorted(d)) != d:
        p = next(p for p in permutations(range(3))
                 if tuple(d[i] for i in p)==tuple(sorted(d)))
        return [(k,r,m,tuple(v[sum(1<<i for i in range(3) if s>>p[i]&1)]
                             for s in range(8)))
                for k,r,m,v in projections(tuple(sorted(d)))]
    tables = {}
    for a,x in OPTIONS[d[0]]:
        for b,y in OPTIONS[d[1]]:
            if a&b:
                continue
            for c,z in OPTIONS[d[2]]:
                if c&(a|b):
                    continue
                s = a|b|c
                k = (s&REGULAR).bit_count()
                sizes = [((s>>(8*i))&255).bit_count() for i in range(3)]
                r = sum(w*(w-1)//2 for w in sizes)
                if r>=7:
                    continue  # p>=0 suffices, and a triple contact is forced
                key = (k,r,max(sizes)<=2)
                v = (D,x.bit_count(),y.bit_count(),(x&y).bit_count(),
                     z.bit_count(),(x&z).bit_count(),(y&z).bit_count(),
                     (x&y&z).bit_count())
                tables.setdefault(key,set()).add(v)
    result = []
    for key,rows in tables.items():
        # Smaller tables give smaller probabilities against any fixed outside state.
        keep = []
        for v in sorted(rows):
            if not any(all(a<=b for a,b in zip(u,v)) for u in keep):
                keep.append(v)
        result.extend((*key,v) for v in keep)
    return result


def shapes(left=(2,2,2), limit=(2,2,2)):
    if not any(left):
        yield ()
        return
    for d in product(*(range(x+1) for x in left)):
        if any(d) and d<=limit:
            for tail in shapes(tuple(x-y for x,y in zip(left,d)),d):
                yield (d,)+tail


def main():
    # A change of basis lets us combine independent clovers by multiplication.
    @lru_cache(None)
    def no_hits(v):
        return tuple(sum((-1)**i.bit_count()*v[i] for i in range(8) if i&s==i)
                     for s in range(8))

    def joint(vectors):
        w = [1]*8
        for v in vectors:
            for i,c in enumerate(no_hits(v)):
                w[i] *= c
        return sum((-1)**i.bit_count()*c for i,c in enumerate(w)),w[0]

    cases = [s for s in shapes() if tuple(sorted(s))==
             min(tuple(sorted(tuple(d[i] for i in p) for d in s))
                 for p in permutations(range(3)))]
    assert len(cases)==23
    lower = {}
    at_most_two = {}
    tested = 0
    for s in cases:
        for rows in product(*(projections(d) for d in s)):
            k = sum(x[0] for x in rows)
            r = sum(x[1] for x in rows)
            if r>=7:
                continue
            a,b = joint([x[3] for x in rows])
            assert 0<=a<=b and b==D**len(s)
            assert 690*a >= (23*(k+2)-30*r)*b
            p = Fraction(a,b)
            lower[r,k] = min(lower.get((r,k),1),p)
            if all(x[2] for x in rows):
                assert 43*a>=k*b
                at_most_two[k] = min(at_most_two.get(k,1),p)
            tested += 1
    print("covers and shapes",D,len(cases),"tests",tested)
    print("minima rounded down in units of 1/10000")
    for r in sorted(set(r for r,k in lower)):
        print("R =",r,[int(10000*lower[r,k]) for k in range(7)])
    print("at most two",[int(10000*at_most_two[k]) for k in range(7)])
    assert Fraction(15*43+12,43*28)==Fraction(6,11)+Fraction(3,13244)
    assert Fraction(47,3)-Fraction(5*28,9)==Fraction(1,9)


if __name__ == "__main__":
    main()
