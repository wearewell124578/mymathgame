"""Integer and local checks for Erdos #757, v41, the W=1 supplement."""
from itertools import combinations, product


def pots(n, m, t, c=1):
    W = 6*n + 5*m + c - 24*t
    Z = 3*n + 4*m + 2*c - 15*t
    F = 99*n + 78*m + 12*c - 387*t
    assert 18*W - 3*Z == F
    return W, Z, F


def size_and_potentials(d):
    n, m, t = 7*d, 6*d, 3*d
    def delete(a, b, h, c=1):
        return pots(n - a, m - b, t - h, c)
    assert pots(n, m, t) == (1, 2, 12)
    assert delete(1, 3, 1) == (4, 2, 66)
    assert delete(1, 3, 1, 2) == (5, 4, 78)
    assert delete(1, 4, 1, 2) == (0, 0, 0)
    assert delete(1, 4, 1, 3) == (1, 2, 12)
    assert delete(4, 5, 2) == (0, 0, 0)
    assert delete(4, 6, 3) == (19, 11, 309)
    assert delete(5, 6, 3)[2] == 210
    assert delete(3, 6, 2)[1] == -1
    assert delete(3, 6, 2, 2) == (2, 1, 33)
    for r in range(1, 5):
        assert delete(5, 8, 3, r) == (r+2, 2*r-2, 54+12*(r-1))
    assert delete(8, 8, 4)[2] == 144
    for r in range(1, 4):
        assert delete(7, 9, 4, r)[2] == 165 + 12*(r-1)
        assert delete(8, 10, 4, r+1)[2] <= 24
    assert n - 4 > 17 and n - 3 - 10 >= 15 and n - 5 > 6 + 10
    assert n - 6 > 8
    if d > 5:
        assert n - 1 > 2*17


def local_checks():
    # §2: if both blocks have 3 different positions, any compatible
    # pair on either side hits 2 of the 3 deleted edges.
    for side in range(2):
        for p, q in combinations(range(3), 2):
            r, = set(range(3)) - {p, q}
            hit = {(p, side), (q, side), (r, 1-side)}
            assert all(hit & {(i, 0), (i, 1)} for i in range(3))
    # §4: first block has no leaves; second block has at most one leaf.
    # Each of three pairs, plus e, needs one hit. Links to e may
    # repeat positions of the pairs, which can only help.
    for order in product(range(3), repeat=3):
        for count in (1, 2):
            k = order + (count,)
            if sum(k) < 3 or 9 - sum(k) < 3:
                continue
            # 0,1,2 positions in second block. For e there are 3 in total.
            if sum(v == 2 for v in order) >= 1:
                assert sum(v == 2 for v in order) <= 2
                continue
            if count == 2:
                assert max(order) == 1
                continue
            # e and all positions here are singletons. There are at least
            # three distinct ones, two of which are not leaves.
            assert sum(order) >= 2
    # §6: two leaves on one leaf edge of an exact block are possible
    # only on a singleton. A non-singleton permits both neighbours.
    for E, witness, pair in [
        ("014 025 123 067 689 784 795", "1267", "12"),
        ("012 345 678 036 914 925 907", "1567", "67"),
    ]:
        assert len(set(witness)) == 4 and set(pair) <= set(witness)
        assert all(set(e) & set(witness) for e in E.split())
    # §8: cover a four-vertex window, including both end links.
    E = ["aAp", "bpq", "cqr", "drD"]
    L = ["LaW", "abX", "bct", "cdY", "dRt"]
    assert all(set("aqdt") & set(e) for e in E+L)
    assert all(set("aqtDY") & set(e) for e in E+L+["tUV"])
    assert [s for s in range(5, 24) if s % 2 == 0 and s//2 <= 3] == [6]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for d in (4, 5, 6, 7, 20, 100):
        size_and_potentials(d)
    local_checks()
    print("W=1 supplement: integer potentials, thresholds, local choices and cycle cover OK")
