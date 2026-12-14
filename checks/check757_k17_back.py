"""Erdos #757, draft 39. Exact arithmetic in the 17 proof, Sections 4.3b-9.
This checks potential transfers and the counts in the two-deletion lemma.
It does not try to certify the graph-theoretic arguments.
"""
from fractions import Fraction as Q
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def changes(n, m, c, t, loss=0):
    p = 3*n+3*m+c-13*t
    w = 6*n+5*m+c-24*t
    z = 3*n+4*m+2*c-15*t
    assert w+z == 3*p
    f = 17*w-3*z+c+loss
    assert f == 93*n+73*m+12*c-363*t+loss == 20*w-9*p+c+loss
    return w, z, f


def delta(*args):
    return changes(*args)[2]


def star(j, b, isolated=0, used=1):
    return delta(-1-isolated, -j, b-1, -used, 1)


def edge(b):
    return delta(0, -1, b-1, 0, 1)


def two_deletions():
    assert 8//3 == 2
    for b in (1, 2):
        assert 6+delta(-2, -3, b-1, -1, 5) <= 6-25 < 0
    # The three external vertices are pairwise at distance at least 3.
    # Verify the obstruction to generating an F7 containing their new edge.
    f7 = list(map(set, ("012", "034", "056", "135", "246")))
    for e in f7:
        rest = [f for f in f7 if f != e]
        adj = {v: set.union(*(f for f in rest if v in f)) - {v} for v in e}
        assert any(adj[x] & adj[y] for x, y in combinations(e, 2))
    for j in (1, 2):
        for i in range(2*j+1):
            d = 1+j-i
            low = 3+2*j-i
            assert 3*d-low == j-2*i <= 2
            if 3*d >= 7:
                assert (j, i, d) == (2, 0, 3)
    assert 3*2-4 == 2
    print("17: two deletions, F7 and tight-family counts PASS")


def arithmetic():
    # Input caps are strict upper bounds throughout.
    X, exact, unique, compat_exception = 10, 20, 25, 32
    assert (7*20-13*3, 24*20-13*9, 11*20+13*(X-1)) == (101, 363, 337)
    assert 101 > 20*4 and 363 > 337
    assert 101*2+363*2-337 >= 20*18
    assert (101-20)*2+363*2-337 >= 20*16
    assert 2*17-3+1-X == 22 and 5*23 == 115
    lo1, lo2, lo3 = (-star(1, 2, used=0), -star(1, 1, used=0), -star(2, 4, used=0))
    assert (lo1, lo2, lo3) == (153, 165, 202)
    # Sections 5.1-5.2.
    a, b = (X+delta(k, 0, 1, 0, k) for k in (1, 2))
    assert a == 116 < lo1
    assert b == 210 < min(2*lo1, 226, 363)
    assert b+delta(1, 1, 0, 1, 1) == 14 < exact
    split = X+star(3, 2)
    assert split == 74
    assert split+2*delta(2, 2, 0, 1, 3) == 18 < exact
    assert split-62 == 12 < exact
    assert split+star(2, 1, 2) == 13 < exact
    assert X+delta(3, 1, 1, 1, 3) == 14 < 30
    # Sections 5.3 and 6. The three new marks are charged separately.
    J = X+star(3, 1)
    assert J == 62
    assert changes(-1, -3, 0, -1)[:2] == (3, 0)
    assert J+edge(1) < 0 and J+edge(3) == 14 < exact
    assert J+edge(2) == 2 < 3
    assert J+star(2, 1, 2) == 1 < 3
    assert 3+changes(0, -1, 1, 0)[0] == 3+changes(-3, -2, 0, -1)[0] == -1
    assert changes(-3, -6, 0, -2, 1) == (0, -3, 10)
    assert X+delta(-3, -6, 0, -2, 2) == 21 < unique
    assert X+delta(-3, -6, 1, -2, 2) == 33 < 35
    assert 33-compat_exception == 1 < 3
    assert X+delta(-5, -6, 0, -3, 3) == 199 < 226
    # Section 7. From X directly to the added edge or the two blocks.
    U = J+delta(-3, -3, 0, -2, 2)
    assert U == 292
    assert changes(-4, -5, 0, -2, 4) == (-1, -2, -7)
    assert X+delta(-4, -5, 0, -2, 4) == 3
    assert X+delta(-4, -5, 0, -2, -3) < 0
    assert U+star(1, 1, 1, 0) == 34
    assert delta(3, 1, 1, 1) == 1
    assert X+delta(-3, -6, 1, -2, 4) == 35
    assert changes(-3, -6, 1, -2)[:2] == (1, -1)
    assert 35-compat_exception == 3 < 6
    assert U+delta(1, 0, 0, 1, 1) == 23 < unique
    assert X+delta(-3, -6, 0, -2, 1) == exact
    assert [U+star(2, b, used=0) for b in range(1, 5)] == [54, 66, 78, 90]
    V = 54
    assert V+edge(2) < 0 and V+edge(3) == 6 < exact
    assert V+star(3, 1, 1) == 13 < exact
    assert V+star(3, 2, 1) == 25 == unique
    assert changes(-7, -11, 0, -4, 2) == (-1, -5, 0)
    assert X+delta(-7, -11, 0, -4, 2) == 10 < 11
    assert U+star(1, 1, used=0) == 127
    # Sections 8-9.
    assert J+star(3, 2, 1) == 33 < 35
    assert X+delta(-8, -8, 0, -4) == 134 < lo1
    caps = [X+delta(-7, -9, b-1, -4) for b in (1, 2, 3)]
    assert caps == [142+12*b for b in (1, 2, 3)] == [154, 166, 178]
    assert caps[2] < lo3 and max(caps)-93 < lo1 and max(caps) < 363
    for b in (1, 2):
        for c in (1, 2):
            after = caps[b-1]+star(1, c, used=0)
            assert after-93 < 0
            if (b, c) != (2, 2):
                assert after <= 1 < 3
    assert 3*(-3+6) == 9 and delta(-3, -6, 0, -2, -9) == 0
    print("17: arithmetic Sections 5-9 PASS")


def endpoint():
    # K = Phi - c + R; no loss term.
    def high(j, b, i):
        return delta(-1-i, -j, b-1, -1)-(b-1)
    assert high(4, 8, 0) == 55 and high(6, 12, 0)+4 < 0
    assert high(4, 7, 1)+4 < 0
    for j in range(4, 7):
        assert high(j, 2*j, 0) == 259-51*j
        assert high(j, j-1, 0) == 248-62*j <= 0
    assert 4+55+10 == 69 < 153
    assert high(4, 2, 0) == -11 and 2-1+4 < 3*2
    assert 363-93-73 == 197 and 363-197 == 166
    assert 2*73-12+6 == 140
    assert 197*38+140 == 21*363+3
    assert Q(197, 363)-Q(70, 129) == Q(1, 15609)
    assert Q(197, 363)-Q(407, 750) == Q(1, 30250)
    print("17: high degrees, constant term, slope PASS")


if __name__ == "__main__":
    two_deletions()
    arithmetic()
    endpoint()
