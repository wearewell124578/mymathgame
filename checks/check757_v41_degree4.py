"""Erdos #757, v41. Finite parts of the 47-point restriction; no dependencies."""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd


def edges(line):
    return [tuple(map(int, s)) for s in line.split()]


U = edges("014 025 123 067 689 784 795")
R = edges("012 034 056 135 278 479 689")
T = edges("012 345 678 036 914 927 958")
L = edges("012 345 678 036 914 925 907")
X = edges("012 345 678 903 914 926 957")
V = [e for e in U if 1 not in e]


def shift(E):
    return [tuple(x + 10 for x in e) for e in E]


M = V + shift(V) + [(20, 2, 12), (20, 0, 4), (20, 10, 14)]


def glue(a, b):
    return U + [(10, a, 14), (10, b, 15)] + shift(U[3:])


atoms = dict(U=U, R=R, T=T, L=L, X=X, M=M, I31=glue(3, 1), I13=glue(1, 3))


def middle_choices(E, assignment=()):
    if len(assignment) == len(E):
        yield assignment
    else:
        for v in E[len(assignment)]:
            if v not in assignment:
                yield from middle_choices(E, assignment + (v,))


def normalized(row):
    h = gcd(*row)
    return [v // h for v in row] if h > 1 else row


def no_realization(E):
    vertices = sorted(set(sum(E, ())))
    n = len(vertices)
    count = 0
    for mid in middle_choices(E):
        count += 1
        A = [[2 if x == t else -int(x in e) for x in vertices]
             for e, t in zip(E, mid)]
        pivots = []
        for j in range(n):
            p = len(pivots)
            i = next((u for u in range(p, len(A)) if A[u][j]), None)
            if i is None:
                continue
            A[p], A[i] = A[i], A[p]
            for i, row in enumerate(A):
                if i != p and row[j]:
                    A[i] = normalized([a * A[p][j] - b * row[j]
                                       for a, b in zip(row, A[p])])
            pivots.append(j)
        # All coordinates as integer linear forms on free variables,
        # with a single common nonzero multiplier.
        scale = 1
        for i, j in enumerate(pivots):
            scale *= A[i][j]
        free = [j for j in range(n) if j not in pivots]
        vec = [tuple(scale * int(j == h) for h in free) for j in range(n)]
        for i, j in enumerate(pivots):
            vec[j] = tuple(-A[i][h] * (scale // A[i][j]) for h in free)
        if len(set(vec)) < n:
            continue
        assert len({tuple(a + b for a, b in zip(u, v))
                    for u, v in combinations(vec, 2)}) < n * (n - 1) // 2
    return count


def check_atoms():
    # Check all templates of the arithmetic obstruction, including non-induced ones.
    forbidden = []
    assignments = 0
    for E, pairings in [(U[3:], ["08 49 56", "09 46 58"]),
                        (L, ["04 15 23", "05 13 24"]),
                        (X, ["04 15 23", "05 13 24"])]:
        for pattern in pairings:
            for P, Q in combinations(edges(pattern), 2):
                assignments += no_realization(E + [(10, *P), (10, *Q)])
                for off in (0, 10):
                    F = [frozenset(v + off for v in e) for e in E]
                    U1 = frozenset(frozenset(v + off for v in e) for e in (P, Q))
                    forbidden.append((set(F), U1))
    print("arithmetic templates", len(forbidden) // 2, "midpoint assignments", assignments)
    answers = {}
    for name, E in atoms.items():
        deg = Counter(sum(E, ()))
        V0 = sorted(deg)
        k = 4 if len(V0) == 10 else 7
        def covers(p):
            return all(set(e).intersection(p) for e in E)
        assert not any(covers(p) for p in combinations(V0, k - 1))
        C = [set(p) for p in combinations(V0, k) if covers(p)]
        assert C
        bit = {v: sum(1 << i for i, c in enumerate(C) if v in c) for v in V0}
        pairs = {(x, y): bit[x] | bit[y] for x, y in combinations(V0, 2)
                 if not any(x in e and y in e for e in E)}
        a = b = 0
        for P, Q in combinations(pairs, 2):
            if not set(P).isdisjoint(Q):
                continue
            hit = pairs[P] & pairs[Q]
            blocked = [v for v in V0 if v not in P + Q and not bit[v] & hit]
            if len(blocked) >= 2:
                a += 1
                present = set(map(frozenset, E))
                slot = frozenset(map(frozenset, (P, Q)))
                assert any(sub <= present and match == slot for sub, match in forbidden)
        for P in pairs:
            for Y in combinations(sorted(set(V0) - set(P)), 3):
                if any(pairs[P] & bit[x] & bit[y] for x, y in combinations(Y, 2)):
                    continue
                b += 1
                assert all(deg[z] != 1 or z in P + Y for z in V0)
        answers[name] = (a, b)
    assert answers == dict(U=(6, 5), R=(0, 3), T=(0, 0), L=(6, 3), X=(6, 15),
                           M=(12, 0), I31=(12, 0), I13=(12, 0))
    print("atom tests", answers)


TYPES = {}


def check_types():
    for n in range(3, 48):
        for d in range(2, n):
            for t in range(1, n + 1):
                g = 59 * n - 24 * d - 129 * t
                W = 11 * n - 5 * d + 1 - 24 * t
                Z = 7 * n - 4 * d + 2 - 15 * t
                if g < 2 * (d - 2) or g > 16 or min(W, Z) < 0:
                    continue
                if (n, d, g) in [(38, 2, 1), (45, 3, 3)]:
                    continue
                assert 2 * W - Z == 3 * (5 * n - 2 * d - 11 * t) >= 0
                if 2 * W == Z and (W or n <= 17):
                    assert n not in TYPES and n == 7 * d - 11 + 11 * W
                    assert g == 2 * (d - 2) + 4 * W and t == 3 * d - 5 + 5 * W
                    TYPES[n] = d, W
    print("admissible block sizes", TYPES)


def profiles(k):
    def visit(n, d, low, sizes):
        if not n and not d:
            yield sizes
        for u in TYPES:
            if low <= u <= n and TYPES[u][0] <= d:
                yield from visit(n - u, d - TYPES[u][0], u, sizes + (u,))
    return visit(47 - k, 2 + 3 * k, 3, ())


def allowed(sizes, E):
    k = Counter(sum(E, ()))
    labels = sorted(k, key=k.get)
    if len(labels) == 1:
        return TYPES[sizes[labels[0]]][0] >= 5
    if len(labels) == 2:
        i, j = labels
        B, A = sizes[i], sizes[j]
        if (i, i) in E or TYPES[A][0] < 3:
            return False
        if k[i] == 2:  # A two loops, two cross links
            return TYPES[A][1] > 0 and TYPES[B][1] != 1
        if k[i] == 3:  # A one loop, three cross links
            return B == 3 and (TYPES[A][1] > 0 or A == 10)
        return False
    if len(labels) == 3:
        i, j, h = labels
        return (all(a != b for a, b in E) and [k[i], k[j], k[h]] == [2, 3, 3]
                and sizes[j] == sizes[h] == 3 and TYPES[sizes[i]][1] != 1)
    return False


def joint(sizes, E, F):
    e, f = Counter(sum(E, ())), Counter(sum(F, ()))
    common = set(e) & set(f)
    if len(common) == 1:
        i, = common
        if sizes[i] == 3 and max(e[i], f[i]) == 3:
            return False
    if len(e) == len(f) == 3 and any(sizes[i] != 3 for i in common):
        return False
    return True


def possible(sizes, k):
    n = len(sizes)
    choices = [E for E in combinations_with_replacement(
                   combinations_with_replacement(range(n), 2), 4) if allowed(sizes, E)]
    def visit(p, F):
        if not F:
            return len(p) == 1
        if not all(allowed(p, E) for E in F):
            return False
        for a, E in enumerate(F):
            touch = set(sum(E, ()))
            joined = 1 + sum(p[i] for i in touch)
            if joined not in TYPES:
                return False
            d = sum(TYPES[p[i]][0] for i in touch) - 3
            W = sum(TYPES[p[i]][1] for i in touch) + 3 - len(touch)
            if TYPES[joined] != (d, W):
                return False
            rest = [i for i in range(len(p)) if i not in touch]
            new = (joined,) + tuple(p[i] for i in rest)
            lab = {i: 0 if i in touch else 1 + rest.index(i) for i in range(len(p))}
            rem = tuple(tuple(tuple(sorted((lab[x], lab[y]))) for x, y in G)
                        for b, G in enumerate(F) if b != a)
            if not visit(new, rem):
                return False
        return True
    for F in combinations_with_replacement(choices, k):
        if not all(joint(sizes, U, V) for U, V in combinations(F, 2)):
            continue
        if visit(sizes, F):
            yield F


def check_family(k):
    A = {}
    for p in profiles(k):
        for F in possible(p, k):
            if k == 3:
                assert p == (3, 3, 3, 35)
                assert all(set(sum(E, ())) == {i, 3} for i, E in enumerate(sorted(
                    F, key=lambda H: min(sum(H, ()))))) 
            A[p] = A.get(p, 0) + 1
    print("s =", k, "block profiles and counts", A)
    if k == 3:
        assert set(A) == {(3, 3, 3, 35)}
    else:
        assert set(A) == {(3, 3, 39), (3, 21, 21), (3, 42), (10, 35), (17, 28)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check_atoms()
    check_types()
    check_family(3)
    check_family(2)
