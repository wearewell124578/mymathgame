"""Draft 43. Two-centre component screens and elementary assignments."""
from itertools import combinations, product
from check757_v42_forty import parts, g


def sizes(x):
    return tuple(a[0] for a in x)


def designate(r):
    n, m, t, w, z = r
    return (w == 0 or (w, z) in ((1, 2), (2, 4))
            or ((w, z) == (2, 1) and n > 8)
            or ((w, z) == (3, 3) and n >= 19)
            or ((w, z) == (4, 5) and n > 16))


def screens():
    cases = []
    for pair in parts(43, 36, 18):
        if len(pair) != 2:
            continue
        for a, b in (pair, pair[::-1]):
            if 18*a[3]-3*a[4] < 66 or a[0] > 3*a[1]:
                continue
            if (b[0], *b[3:]) in {(14, 1, 2), (25, 2, 4), (17, 0, 0)}:
                continue
            cases.append((a, b))
    assert {a[3:] for a, b in cases} == {(4, 2), (5, 4), (6, 6), (5, 7), (8, 7)}
    assert {(a[0], b[0], b[3:]) for a, b in cases if a[0] == 6} == {(6, 37, (4, 5))}
    assert {a[0] for a, b in cases if a[3:] == (5, 7)} == {34}
    assert {(a[0], b[0], b[3:]) for a, b in cases if a[3:] == (8, 7)} == {
        (40, 3, (0, 0)), (33, 10, (0, 0))}
    data = parts(41, 33, 17)
    assert {sizes(x) for x in data if len(x) == 2} == {
        (3, 38), (8, 33), (10, 31), (12, 29), (14, 27), (15, 26),
        (16, 25), (17, 24), (19, 22)}
    for x in data:
        if len(x) == 2:
            assert all(18*r[3]-3*r[4] < 66 or
                       (r[3:] in {(4, 2), (5, 4), (6, 6)} and r[0] != 6) for r in x)
            if sizes(x) in {(15, 26), (19, 22)}:
                assert all(map(designate, x))
        if len(x) == 3:
            assert sum(r[3] for r in x) == sum(r[4] for r in x) == 6
    assert {sizes(x) for x in data if len(x) == 3
            and sum(not designate(r) for r in x) >= 2} == {(8, 8, 25), (12, 12, 17)}
    assert {sizes(x) for x in parts(41, 32, 17) if len(x) <= 3} == {(10, 14, 17)}
    assert g(43, 36, 18) == 47 and g(41, 33, 17) == 34 and g(33, 29, 14) == 45
    print('Component screens PASS')


def triangle():
    ed = [{0, 1, 2}, {2, 3, 4}, {0, 4, 5}]
    C = [set(a) for a in combinations(range(6), 2) if all(set(a) & e for e in ed)]
    assert len(C) == 6
    for t in range(6):
        bad = [a for a in range(6) if a != t and {t, a} not in C]
        for a, b in combinations(bad, 2):
            if not any({a, b} <= e for e in ed):
                assert len({a, b, t} & {1, 3, 5}) >= 2
    print('Six-vertex assignments PASS')


def patterns():
    # Endpoints 0..4 concern x, 5..9 concern y. Values 0 and 1 denote A and B.
    # B is fully compatible or has only a single leaf and its two neighbours
    # as possible incompatibilities. A is used only to hit one target or two
    # entire pairs. Distinct labels for all positions are already assumed.
    def can_restore(i, B, ok):
        for a, b in product((i+1, i+2), (i+3, i+4)):
            chosen = {i, a, b}
            if len(chosen-B) <= 1 and len(chosen & B) <= 2 and ok(chosen & B):
                return True
        return False

    def can_restore_both(B, ok):
        jobs = [{1, 2}, {3, 4}, {6, 7}, {8, 9}]
        for i, j in combinations(range(4), 2):
            if (jobs[i] | jobs[j]) & B:
                continue
            r, s = [t & B for h, t in enumerate(jobs) if h not in (i, j)]
            if any(ok({a, b}) for a, b in product(r, s)):
                return True
        # One entire pair in A and a choice between two distinct A positions
        # from the same other side. K22 fails for the first pair vs these two.
        for i, j, k, l in ((0,1,2,3), (1,0,2,3), (2,3,0,1), (3,2,0,1)):
            if jobs[i] & B or not jobs[j] & B:
                continue
            if any(len(jobs[h] & B) != 1 for h in (k, l)):
                continue
            if all(any(ok({a,b}) for a,b in product(jobs[j] & B, jobs[h] & B))
                   for h in (k, l)):
                return True
        return False

    V = set(range(10))
    for bits in product(range(2), repeat=10):
        B = {i for i in V if bits[i]}
        if any(not 0 < sum(bits[i:i+5]) < 5 for i in (0, 5)):
            continue
        if any(sum(bits[i+1:i+5]) in (0, 4) for i in (0, 5)):
            continue  # two entire pairs in a single block
        cases = [(None, ())]
        if len(B) >= 5:
            # A whole pair cannot lie on the same leaf edge. Also allow
            # just one visible neighbour or none in the ten marked positions.
            cases.extend((t, p) for t in B for size in (1, 2)
                         for p in combinations(B-{t}, size)
                         if not any(pair <= ({t} | set(p))
                                    for pair in ({1, 2}, {3, 4}, {6, 7}, {8, 9})))
        for leaf, nbrs in cases:
            def ok(S):
                return leaf not in S or not (set(nbrs) & S)
            assert (can_restore(0, B, ok) or can_restore(5, B, ok)
                    or can_restore_both(B, ok)), (B, leaf, nbrs)
    print('Two-block assignments PASS')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    screens()
    triangle()
    patterns()
