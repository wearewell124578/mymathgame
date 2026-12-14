"""Draft 43. Independent finite checks for the six-centre argument."""
from collections import Counter
from itertools import combinations, permutations, product

SIDES = ((0, 1), (2, 3))
CHOICES = tuple(product(*SIDES))
GROUPS = (0, 1, 2)
ORDERED = tuple(permutations(GROUPS))
# The local group labels run from 0 to 3. In a triple of groups, we use
# 4*i + a for the member labelled a in group i, and 12 + i for its centre.


def matrices():
    row_sets = ((), (0,), (1,), (2,), (3,)) + SIDES
    allowed = 0
    blocked = []
    for rows in product(row_sets, repeat=4):
        contacts = frozenset((a, b) for a, row in enumerate(rows) for b in row)
        if any(len({a // 2 for a, b in contacts if b == j}) > 1 for j in range(4)):
            continue
        allowed += 1
        joint = [(u, v) for u, v in product(CHOICES, repeat=2)
                 if not any(a in u and b in v for a, b in contacts)]
        if joint:
            # If all joint choices leave no leaf, no selected point can
            # touch even an unselected member of the other group.
            if all(not any(a in u or b in v for a, b in contacts) for u, v in joint):
                assert not contacts
            continue
        if any(all(pair in contacts for pair in product(side1, side2))
               for side1, side2 in product(SIDES, repeat=2)):
            continue  # excluded by section 2

        # Check both shapes and the absence of a two-edge matching in a cell.
        for a, b in contacts:
            assert (a ^ 1, b ^ 1) not in contacts
        A = Counter(a for a, b in contacts)
        B = Counter(b for a, b in contacts)
        if len(contacts) == 4:
            P, Q = sorted((A, B), key=len)
            assert sorted(P.values()) == [2, 2] and len({a // 2 for a in P}) == 1
            assert sorted(Q.values()) == [1, 1, 1, 1]
            available = (Q,)
        else:
            assert len(contacts) == 5
            assert sorted(A.values()) == sorted(B.values()) == [1, 1, 1, 2]
            a = next(t for t in A if A[t] == 2)
            b = next(t for t in B if B[t] == 2)
            assert contacts == {(a, b ^ 2), (a, b ^ 3), (a ^ 1, b ^ 1),
                                (a ^ 2, b), (a ^ 3, b)}
            available = (A, B)
        assert all(min(degrees[v] for v in side) <= 1
                   for degrees in available for side in SIDES)
        blocked.append(contacts)
    assert allowed == 743
    assert Counter(map(len, blocked)) == {4: 8, 5: 16}
    print("Contact matrices: 743 allowed, 8 + 16 pairwise obstructions")
    return blocked


def triples(ab, bc, ca):
    # Every uncombined contact pair uses one arm at each end. Each actual
    # triple saves one arm at all three of its vertices. Overlap is forbidden
    # only on a pair of vertices, not on a single vertex.
    edges = ([(a, b + 4) for a, b in ab] + [(b + 4, c + 8) for b, c in bc] +
             [(a, c + 8) for c, a in ca])
    deg = Counter(v for e in edges for v in e)
    candidates = [(a, b + 4, c + 8) for a, b in ab for c in range(4)
                  if (b, c) in bc and (c, a) in ca]
    required = sum(max(0, deg[v] - 2) for v in range(12))
    for r in range((required + 2) // 3, len(candidates) + 1):
        for tri in combinations(candidates, r):
            occupied = {pair for e in tri for pair in combinations(e, 2)}
            if len(occupied) != 3 * r:
                continue
            arm = deg.copy()
            arm.subtract(v for e in tri for v in e)
            if max(arm.values()) > 2:
                continue
            chord = [e for e in edges if e not in occupied]
            singles = [(v,) for v in range(12) for _ in range(2 - arm[v])]
            yield edges, tri, chord, singles


def covers(local, chosen, omit=None):
    assert len(chosen) == 7
    assert all(chosen.intersection(e) for e in local if e != omit)


def inspect(edges, tri, chord, singles):
    x = {}
    for i, j, k in ORDERED:
        v, = [a for a in range(4 * i, 4 * i + 4)
              if sum(a in e and any(b // 4 == j for b in e) for e in edges) == 2]
        x[i, j] = v
    assert len(set(x.values())) == 6
    sides = [(x[i, j] // 2 == x[i, k] // 2) for i, j, k in ORDERED]
    central = [(12 + i, 4 * i + a, 4 * i + a + 1) for i in GROUPS for a in (0, 2)]
    local = central + list(tri) + chord + singles
    assert all(sum(v in e for e in local) == 3 for v in range(12))
    if not any(sides):
        assert (len(tri), len(chord), len(singles)) == (2, 9, 0)
        for i, j, k in ORDERED:
            assert tuple(sorted([x[i, j], x[j, k], x[k, i]])) in tri
            cyc = ((i, j), (j, k), (k, i))
            chosen = ({x[a, b] ^ 1 for a, b in cyc} |
                      {x[b, a] for a, b in cyc} | {x[i, j]})
            covers(local, chosen)
        return "opposite"
    assert all(sides)
    assert (len(tri), len(chord), len(singles)) == (3, 6, 3)
    z = {v // 4: v for v, in singles}
    assert len(z) == 3
    t = {i: z[i] ^ 1 for i in GROUPS}
    omitted = set()
    for i, j, k in ORDERED:
        assert tuple(sorted([x[j, i], x[k, i], z[i]])) in tri
        e = tuple(sorted([t[i], x[j, i]]))
        assert e in chord
        covers(local, {z[i], z[j], z[k], t[j], x[k, i], x[i, k], x[j, k]}, e)
        covers(local, {z[j], z[k], t[i], t[k], x[i, j], x[k, j], x[j, i]}, (z[i],))
        omitted.update([e, (z[i],)])
    assert omitted == set(chord + singles)
    return "same"


def triple_check(blocked):
    total = Counter()
    for ab, bc, ca in product(blocked, repeat=3):
        for entry in triples(ab, bc, ca):
            total[inspect(*entry)] += 1
    assert total == {"opposite": 512, "same": 512}
    print("Triples: 13824 matrix triples, 512 + 512 arm assignments, covers passed")


def potential():
    def g(n, m, tau):
        return 35 * n + 24 * m - 129 * tau
    assert g(47, 45, 21) == 16
    assert g(43, 39, 18) == 119 and g(43, 40, 19) == 14
    assert g(32, 28, 14) == -14 and g(32, 27, 13) == 91
    assert 91 < 35 + 59 and 91 < 95
    # An edge wholly in D supplies only three positions across components.
    rows = set()
    for isolated, edges4, edges5, paths in product(range(7), repeat=4):
        if isolated + 2 * (edges4 + edges5) + 3 * paths != 6:
            continue
        M = 4 * edges4 + 5 * edges5 + 8 * paths
        groups = isolated + edges4 + edges5 + paths
        assert M <= 16 and groups >= 2
        independent = isolated + edges4 + edges5 + 2 * paths
        assert 3 * 2 * independent > 17
        pure = 33 - M - (48 - 2 * M)
        if pure >= 0:
            rows.add((isolated, edges4, edges5, paths, pure))
            assert 3 * pure < 3 * groups
    assert rows == {(0, 0, 3, 0, 0), (0, 0, 0, 2, 1)}
    print("Potentials and six-centre counts passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    triple_check(matrices())
    potential()
