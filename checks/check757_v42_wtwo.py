"""Draft 42. Arithmetic and finite lemmas in the W=2 argument. Use Python 3.10+."""
from collections import Counter
from itertools import combinations, product
from check757_v41_21 import (
    M, U, L, atoms, joined, label, covers, deg, compatible, near, hit, eight, leaf
)


def exact17():
    graphs = [M, atoms['I31'], atoms['I13']]
    graphs.extend(e for a, b in product((U, L), repeat=2) for e in joined(a, b))
    assert len(graphs) == 19
    patterns = Counter()
    for E in graphs:
        E = label(E)
        d = deg(E)
        assert len(E) == 13 and len(d) == 17 and Counter(d.values()) == {2: 12, 3: 5}
        C = covers(E, 7)
        assert C and not covers(E, 6)
        m = compatible(C, 17)
        assert all(m[x] & m[y] for x, y in combinations(d, 2))
        D = [x for x in d if d[x] == 2]
        nonadjacent = [(hit((a, b)), m[a] | m[b]) for a, b in combinations(D, 2) if not near(E, a, b)]
        # Any three disjoint internally nonadjacent pairs are jointly hit.
        matched = 0
        for (p, P), (q, Q), (r, R) in combinations(nonadjacent, 3):
            if (p & q) or (p & r) or (q & r):
                continue
            assert P & Q & R, (E, p, q, r)
            matched += 1
        # After restoring a redundant edge, no K22 with two adjacent groups remains.
        cross = 0
        for e in combinations(D, 3):
            if any(near(E, a, b) for a, b in combinations(e, 2)):
                continue
            keep = m[e[0]] | m[e[1]] | m[e[2]]
            groups = [(hit((a, b)), m[a] | m[b])
                      for a, b in combinations(sorted(set(D) - set(e)), 2) if near(E, a, b)]
            for (p, P), (q, Q) in combinations(groups, 2):
                if p & q:
                    continue
                assert keep & P & Q, (E, e, p, q)
                cross += 1
        assert matched > 0 and cross > 0
        patterns[(matched, cross)] += 1
    print("19 labelled tables (three pairs, adjacent groups after an edge):", dict(patterns))
    print("Total checks:", *(sum(x[i] * n for x, n in patterns.items()) for i in (0, 1)))


def small8():
    graphs = eight()
    assert len(graphs) == 2
    assert set(map(tuple, graphs)) == {
        ((0, 1, 2), (1, 4, 7), (2, 3, 4), (3, 6, 7), (4, 5, 6)),
        ((0, 1, 2), (1, 6, 7), (2, 3, 4), (3, 5, 7), (4, 5, 6))
    }
    for E in graphs:
        d = deg(E)
        m = compatible(covers(E, 3), 8)
        assert all(m)
        D = sorted(x for x in d if d[x] < 3)
        blocked = []
        for a, b in combinations(D, 2):
            if near(E, a, b):
                continue
            missing = [x for x in D if not m[x] & (m[a] | m[b])]
            assert len(missing) <= 1
            if missing:
                s = missing[0]
                assert d[s] == 1 and set(leaf(E)) <= {s, a, b}
                blocked.append((a, b, s))
        print("Eight-point exceptional positions (a,b,s):", blocked)


def F(wz):
    w, z = wz
    return 18*w - 3*z


def change(start, n, m, c, t):
    w, z = start
    out = (w+6*n+5*m+c-24*t, z+3*n+4*m+2*c-15*t)
    assert F(out)-F(start) == 99*n+78*m+12*c-387*t
    return out


def arithmetic():
    E, A, B, X, C = (0, 0), (1, 2), (2, 1), (2, 4), (3, 3)
    assert [F(p) for p in (E,A,B,X,C)] == [0,12,33,24,45]
    for w, z in (A, B, X, C):
        for b in (1, 2):
            g = change((w, z), -2, -3, b-1, -1)
            assert g == (w-3+b-1, z-3+2*(b-1))
    assert change(C, -2, -3, 0, -1) == E and change(C, -2, -3, 1, -1) == A
    assert change(B, -2, -3, 1, -1) == E
    V = change(B, -3, -3, 0, -2)
    assert V == (17, 10) and change(V, 1, 0, 1, 1) == E
    for b in range(1, 5):
        g = change(V, -1, -2, b-1, 0)
        assert g == (b, 2*b-3) and F(g) == 12*b+9
    D = change(B, -4, -4, 0, -2)
    assert D == (6, 3) and F(D) == 99
    assert change(D, 0, -1, 1, 0) == B and change(D, 0, -1, 2, 0) == C
    for i in range(3):
        for k in range(1, 5-i):
            g = change(D, -1-i, -2, k-1, -1)
            assert g == (13+k-6*i, 5+2*k-3*i)
            assert F(g) == 231+12*(k-1)-99*i
    assert change(D,-3,-2,0,-1) == B
    assert change((15,9),-1,-2,1,0) == E
    assert change(X,-4,-4,0,-2) == (6,6)
    assert change(X,-4,-5,0,-2) == A
    assert change(X,-1,-3,1,-1) == (6,6)
    assert change((6,6),-3,-2,0,-1) == X
    J = change(X, -1, -3, 0, -1)
    assert J == (5,4)
    assert [change(J,0,-1,k-1,0) for k in (1,2,3)] == [E,A,X]
    assert change(J,-3,-2,0,-1) == A
    U0 = change(J,-3,-3,0,-2)
    assert U0 == (20,13)
    assert change(U0,0,1,0,1) == A
    assert change(U0,1,0,1,1) == C
    assert change(U0,1,0,0,1) == B
    assert [change(X,-3,-6,k-1,-2) for k in (1,2)] == [B,C]
    for b in (1,2,3,4):
        v = change(U0,-1,-2,b-1,0)
        assert v == (b+3,2*b) and F(v) == 66+12*(b-1)
    assert [change((4,2),0,-1,k-1,0) for k in (2,3)] == [E,A]
    assert change((4,2),-2,-3,1,-1) == B
    assert change((4,2),-3,-2,0,-1) == E
    assert F(change(X,-5,-6,0,-3)) == 222
    assert F(change(X,-8,-8,0,-4)) == 156
    for b in (1,2,3):
        assert F(change(X,-7,-9,b-1,-4)) == 177+12*(b-1)
    # Every candidate split before the K22 classification.
    for b in (2,3):
        states = [(w,z) for w in range(b+4) for z in range(2*b+1)
                  if not (w+z)%3 and F((w,z))>=0 and (w!=1 or z==2)]
        remaining = set()
        for blocks in product(states,repeat=b):
            if tuple(map(sum,zip(*blocks))) != (b+3,2*b):
                continue
            if F(blocks[0])>=66:
                remaining.add(blocks[0])
        assert remaining == {(i+3,2*i) for i in range(1,b+1)}
    print("W,Z arithmetic and K22 split thresholds passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    arithmetic()
    small8()
    exact17()
