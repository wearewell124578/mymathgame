"""Finite checks for Erdos757_v39_leaves.md. Standard library, Python 3.10+."""
from itertools import combinations, product
from collections import Counter


def g(n, m, tau):
    return 35 * n + 24 * m - 129 * tau


def check_arithmetic():
    # (removed vertices, removed edges, decrease in tau)
    def change(n, m, t):
        return -g(n, m, t)

    assert [change(1, d, 0) for d in range(5)] == [-35, -59, -83, -107, -131]
    assert [change(1, d, 1) for d in range(1, 5)] == [70, 46, 22, -2]
    assert change(2, 1, 1) == 35
    assert change(3, 3, 1) == -48 and change(3, 3, 2) == 81
    assert g(1, 1, 1) == -70 and g(1, 2, 1) == -46
    assert change(2, 4, 1) == -37
    assert change(2, 4, 1) + g(1, 1, 1) == -107
    assert change(4, 4, 1) == -107
    assert 119 + change(4, 4, 0) < 0
    assert [(d, w) for d in range(5, 25) for w in range(13)
            if 3*w - 6*(d-2) >= 18] == [(5, 12)]
    assert 3*12 - 6*(25-2) < 18  # the omitted tail decreases strictly
    assert [n for n in range(129) if (59*n - 24*3 - 38) % 129 == 0] == [109]
    assert [n for n in range(129) if (59*n - 24*5 - 12) % 129 == 0] == [105]
    assert g(43, 41, 19) == 38
    assert g(42, 40, 18) == 108
    assert g(41, 38, 18) == 25
    assert g(40, 37, 17) == 95
    assert [(j, g(37, 37-j, 16)) for j in range(2, 5)] == [(2, 71), (3, 47), (4, 23)]
    assert g(36, 34, 16) == 12
    print("g increments, residues, and the 43-point branch: OK")


def partitions(length):
    """Restricted-growth words enumerate partitions of the labelled positions."""
    if length == 0:
        yield ()
        return
    for p in partitions(length - 1):
        for j in range(max(p, default=-1) + 2):
            yield p + (j,)


def check_single_edges():
    # Rows are independent triples. 0,1 and 2,3 are the two pairs.
    stats = Counter()
    for a in partitions(4):
        if a[0] == a[1] or a[2] == a[3]:
            continue
        # One more row represents any vertex outside all rows meeting the pairs.
        rows = []
        new = 4
        for row in range(max(a) + 2):
            v = [i for i, j in enumerate(a) if j == row]
            v.extend(range(new, new + 3 - len(v)))
            new = max(new, max(v) + 1)
            assert len(v) == 3
            rows.append(v)
        candidates = {x for row in rows for x in row}
        assert len(candidates) == 3 * len(rows)
        eligible = set()
        for cover in product(*rows):
            if set(cover) & {0, 1} and set(cover) & {2, 3}:
                eligible.update(cover)
        blocked = candidates - eligible
        assert not blocked & {0, 1, 2, 3}
        assert len(blocked) == (2 if set(a[:2]) == set(a[2:]) else 0)
        stats[len(blocked)] += 1
    assert stats == {0: 5, 2: 2}
    print("Independent triples, number of blocked vertices -> partitions:", dict(stats))


def check_components():
    # L=0 contains t. For each of the other four positions, only its
    # component is recorded. The witness choices below use Lemma 1.
    residual = []
    for assignment in partitions(5):
        t, p, q, r, s = assignment
        assert t == 0
        first, second = (p, q), (r, s)
        # A complete pair in L, plus the other requirement outside L.
        if (first == (0, 0) and any(second)) or (second == (0, 0) and any(first)):
            continue
        # An entire pair outside L. If both pairs meet the outside,
        # specify any outside point of the other pair and hit this one.
        if 0 not in first or 0 not in second:
            continue
        if any(i and j and i != j for i in first for j in second):
            continue
        residual.append(assignment)
        assert assignment == (0,) * 5 or (
            sorted(first) == sorted(second) == [0, 1])
    assert len(residual) == 5
    print("Component partitions: 52 examined, 1 internal and 4 split patterns remain")


def check_group_patterns():
    groups = [(0, 1), (2, 3), (4, 5)]
    ij = tuple(combinations(range(3), 2))
    pairs = [(a, b) for i, j in ij for a in groups[i] for b in groups[j]]
    survivors = []
    for mask in range(1 << len(pairs)):
        adj = {p for bit, p in enumerate(pairs) if mask >> bit & 1}
        if len(adj) == len(pairs):
            continue

        def linked(a, b):
            return int((min(a, b), max(a, b)) in adj)

        ok = True
        for a, b in pairs:
            if linked(a, b):
                continue
            # The other point in either group loses no edge.
            if linked(a ^ 1, b) or linked(a, b ^ 1):
                ok = False
                break
            # In the third group each degree falls from two to one.
            for c in groups[3 - a//2 - b//2]:
                if linked(a, c) + linked(b, c) != 1:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            survivors.append(adj)
    assert len(survivors) == 3
    for i, j in ij:
        assert set(product(groups[i], groups[j])) in survivors
    print("Group adjacencies: 4096 examined, only 3 single K_2,2 patterns survive")


def check_next_level():
    def allowed(limit):
        for n in range(3, limit+1):
            for d in range(2, n):
                for tau in range(1, n+1):
                    score = g(n, n-d, tau)
                    if score >= 2*(d-2) and 7*n-4*d+2 >= 15*tau:
                        yield n, d, tau, score
    assert [a[:3] for a in allowed(77) if a[3] == 39] == [(15,3,6), (18,5,7), (21,7,8)]
    assert [a for a in allowed(17) if a[3] <= 13 and a[3] % 2] == [(8,3,3,13)]
    assert g(52, 50, 23) == 53 and (53-40)//2 == 6
    table = [a[:3] for a in allowed(46) if a[3] == 41]
    assert table == [(19,2,8), (22,4,9), (25,6,10), (28,8,11)]
    assert [7*(n-4)-4*(d+2)+2-15*(t-2) for n,d,t in table] == [1,-1,-3,-5]
    assert [a for a in allowed(23) if a[3] <= 4 and a[1] == 3] == [(10,3,4,2)]
    assert (46-19)//3 == 9 and 53-2*6 == 41
    print("g=41 and the six degree-four vertices: OK")
    assert 25 - 93 - 3*73 + 12 + 363 - 1 == 87 < 89
    assert 87 + 125 - 195 == 17 < 20 and 87 - 72 == 15 < 20
    assert 25 - 3*93 - 3*73 + 2*363 == 253 < 255
    assert 21 - 4 + 1 < 20 and 27 - 3 + 1 == 25
    print("Phi+R <= 25 leaf lemma: arithmetic OK")
    for lines in ("014 025 123 067 689 784 795", "012 345 678 036 914 925 907"):
        edges = [set(s) for s in lines.split()]
        degree = Counter(v for e in edges for v in e)
        for v, d in degree.items():
            if d == 2:
                assert any(degree[w] == 3 for e in edges if v in e for w in e)
    print("g=39 and odd low g classification, U/L adjacencies: OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active.")
    check_arithmetic()
    check_single_edges()
    check_components()
    check_group_patterns()
    check_next_level()
