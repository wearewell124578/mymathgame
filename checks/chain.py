"""Finite checks for CHAIN.md. Python 3.10+, no files or external packages."""
from itertools import combinations, combinations_with_replacement, chain
from math import gcd

O = (0, 49, 75, 83, 98, 101, 117, 119, 121, 159, 269)
I = frozenset(range(1, 10))
OUT = frozenset((5, 7))
SEEDS = ("5", "15", "357", "1356", "12356", "123567", "1234567",
         "12345678", "123456789")
EDGES = {(0, 1, 4), (1, 2, 5), (1, 3, 6), (1, 9, 10), (2, 4, 8),
         (2, 6, 9), (3, 5, 7), (3, 8, 9), (6, 7, 8)}


def powerset(s):
    return [frozenset(x) for i in range(len(s)+1) for x in combinations(sorted(s), i)]


def sidon(xs):
    sums = [x+y for x, y in combinations_with_replacement(xs, 2)]
    return len(set(sums)) == len(sums)


def relations(xs):
    """Return every nontrivial sum collision as a 3-AP. Fail on any other type."""
    seen = {}
    result = set()
    for a, b in combinations_with_replacement(sorted(xs), 2):
        if a+b in seen:
            c, d = seen[a+b]
            triple = tuple(sorted({a, b, c, d}))
            assert len(triple) == 3 and triple[0]+triple[2] == 2*triple[1]
            result.add(triple)
        seen[a+b] = a, b
    return result


def block_checks():
    assert gcd(18, 269) == 1
    assert all((O[i]+O[j]) % 269 for i in I for j in I)
    assert relations(O) == {tuple(O[i] for i in e) for e in EDGES}
    assert all(len(set(a) & set(b)) <= 1 for a, b in combinations(EDGES, 2))
    assert not any({0, 10} <= set(e) for e in EDGES)
    inputs = powerset((0, 10))
    masks = powerset(I)
    table = {}
    trials = 0
    for r in inputs:
        for b in masks:
            best = 0
            for a in powerset(b):
                trials += 1
                if sidon([O[i] for i in a | r]):
                    best = max(best, len(a))
            table[r, b] = best
    assert trials == 4*3**9
    print("Root/completion checks:", trials)
    for r, expected in [(inputs[0], [0,1,2,2,3,4,4,5,5,6]),
                        (inputs[-1], [0,1,1,2,3,3,4,4,5,5])]:
        row = [min(table[r, b] for b in masks if len(b) == k) for k in range(10)]
        assert row == expected
        print("Minimum gains for roots", sorted(r), row)
    for r in inputs:
        assert table[r, I] == (5 if r else 6)
        assert table[r, I-OUT] == (4 if r else 5)
        bad = {tuple(sorted(b)) for b in masks if len(b) == 2 and table[r, b] < 2}
        assert bad == ({(1,4)} if 0 in r else set()) | ({(1,9)} if 10 in r else set())
    for a, omit in [("23456", 7), ("12378", 5)]:
        b = frozenset(map(int, a))
        assert omit not in b and table[inputs[-1], b] == len(b) == 5
    for s, seed in enumerate(SEEDS, 1):
        b = frozenset(map(int, seed))
        assert len(b) == s and table[inputs[0], b] == upper(s)
        assert table[inputs[0], b-OUT] == upper(s)-1


def upper(n):
    return (5*n+11)//9


def lower(n):
    # External input zhd7uf. Only the rounding and comparison are checked here.
    return (6*n+14)//11


def layers(k):
    """Lists of coordinates for copies 0..k, all scaled by 269**k."""
    shift, step = 0, 269**k
    for j in range(k+1):
        yield tuple(shift + step*x for x in O)
        if j < k:
            shift += 101*step
            step = step//269*18


def witness(n):
    """An n-point integer set with largest Sidon subset of size upper(n)."""
    if n < 1:
        raise ValueError("n must be positive")
    k, t = divmod(n-1, 9)
    return sorted(p[i] for j, p in enumerate(layers(k))
                  for i in (map(int, SEEDS[t]) if j == 0 else I))


def crosscheck():
    # Check all depths needed for the rounded coincidences, directly on integers.
    copies = list(layers(11))
    all_points = set(chain.from_iterable(copies))
    assert len(all_points) == 2 + 9*len(copies)
    triples = {tuple(p[i] for i in e) for p in copies for e in EDGES}
    assert len(triples) == 9*len(copies) and relations(all_points) == triples
    # Independent maximum by retaining each exact choice of shared coordinates.
    for n in range(1, 102):
        points = set(witness(n))
        assert len(points) == n
        available = set()
        states = {frozenset(): 0}
        for p in layers((n-1)//9):
            new = frozenset(p[i] for i in I) & points
            assert not new & available
            available |= new
            outputs = frozenset(p[i] for i in OUT)
            best = {}
            for chosen in powerset(new):
                out = chosen & outputs
                for old, size in states.items():
                    if sidon(sorted(chosen | old)):
                        best[out] = max(best.get(out, 0), size + len(chosen))
            states = best
        assert available == points and max(states.values()) == upper(n)
    print("Integer witnesses and transfer computation passed for n = 1..101.")
    hits = [n for n in range(1,102) if lower(n) == upper(n)]
    assert len(hits) == 53 and hits[-3:] == [82,84,93]
    print(len(hits), "coincidences:", *hits)
    print("All finite checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O or PYTHONOPTIMIZE.")
    block_checks()
    crosscheck()

