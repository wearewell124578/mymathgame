"""Draft 43, Sections 5-9. Finite calculations only. Use standard Python 3."""
from itertools import combinations, combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Run without -O")

def change(n, m, c, t, loss=0):
    W = 6*n + 5*m + c - 24*t
    Z = 3*n + 4*m + 2*c - 15*t
    P = 3*n + 3*m + c - 13*t
    d = n - m
    value = 8*W - 3*Z + 7*c - d + loss
    assert W + Z == 3*P
    assert value == 38*n + 29*m + 9*c - 147*t + loss
    assert value == 11*W - 9*P + 7*c - d + loss
    assert n == 7*d - 11*c + 24*P - 13*W
    return value, W, Z, d

def f(*args):
    return change(*args)[0]

def star(j, b=1, i=0, hit=1, loss=1):
    return f(-1-i, -j, b-1, -hit, loss)

def edge(b):
    return f(0, -1, b-1, 0, 1)

def ceiling(a, b):
    return (a+b-1)//b

def small():
    for n, d, t, cost in [(3, 2, 1, 5), (10, 3, 4, 4), (17, 4, 7, 3)]:
        assert change(n, n-d, 1, t) == (cost, 0, 0, d)
    assert change(14, 12, 1, 6, -2) == (5, 1, 2, 2)
    assert change(25, 23, 1, 11, -4) == (5, 2, 4, 2)
    assert 12-5 < 8 and 25 < 5*3*2
    # 55 n >= (7*55-65) d + (24*55-9*65) P -11*55+65 -65*R
    assert (55+65//5, 7*55-65, 24*55-9*65, 11*55-65) == (68, 320, 735, 540)
    assert 320 > 4*68
    assert [ceiling(320*2+735*p-540, 68) for p in (2, 3)] == [24, 34]
    assert ceiling(14*5+13, 12) == 7
    assert 7*7-13 >= 24
    assert 24-4 > 14 and 34-4 > 25
    assert -star(1, 2, 0, 0) == 57
    assert -star(2, 4, 0, 0) == 68
    assert [edge(i) for i in range(1, 4)] == [-28, -19, -10]
    print("Small components, order bounds and single contacts PASS")

def numerics():
    S = 7
    # 5
    assert [S + f(i, 0, 1, 0, i) for i in (1, 2)] == [55, 94]
    assert 94 + f(1, 1, 0, 1, 1) == 15
    assert [20+edge(i) for i in range(1, 4)] == [-8, 1, 10]
    # In a cumulative bound every block with cost below 3 pays three new marks.
    assert min(w + 3*(w < 3) for w in range(11)) == 3
    assert 4+2*3 == 10
    assert S+star(3, 6) == 75 < 2*57 and S+star(3, 3) == 48 < 57
    assert S+star(3, 2) == 39
    assert S+f(3, 1, 1, 1) == 12 and S+f(3, 1, 1, 1, 3) == 15
    assert 39-4+star(2, 1, 2, 1, 0) == 10
    assert -star(2, 1, 2, 1, 0)+4 == 29
    J = S+star(3)
    assert J == 30 and [J+edge(i) for i in range(1, 4)] == [2, 11, 20]
    assert 20 == 14+3+3
    assert 11-5 == 6
    assert J+star(3, 5, 1) == 51 and J+star(3, 2, 2) < 0
    assert [J+star(2, i, 2) for i in (1, 2)] == [6, 15]
    assert change(-4, -5, 0, -2) == (-3, -1, -2, 1)
    assert 6-5-2 <= 6-6 == 0
    # 6
    assert change(-3, -6, 1, -2, 2) == (17, 1, -1, 3)
    assert S+17 == 24 and 24-4 == 20
    assert change(-3, -6, 0, -2, 2) == (8, 0, -3, 3)
    assert S+8 == 15 and 15+edge(3) == 5
    assert S+f(-3, -6, 0, -2, 1) == 14
    assert S+f(-5, -6, 0, -3, 3) == 87

    # 7
    U = J + f(-3, -3, 0, -2, 2)
    assert U == 125 and change(-4, -6, 0, -3, 3) == (118, 18, 9, 2)
    assert S+f(-4, -5, 0, -2, 3) == S
    assert S+f(-3, -6, 1, -2, 4) == 26
    assert 26-4 == 22 and [22+edge(i) for i in range(1, 4)] == [-6, 3, 12]
    for k, delta in [(5, 0), (5, 1), (6, 1)]:
        for j in range(1, 11):
            lost = 0 if j == 1 and k == 5 else delta
            assert 25 + f(-2, -3, 0, -1, lost-k-j) <= 3
    assert S+f(-3, -6, 1, -2, 1) == 23 and 23-4 == 19
    assert U+f(1, 0, 0, 1, 1) == 17
    V = J+f(-4, -5, 0, -2, 2)
    assert V == 29 and change(-5, -8, 0, -3, 3) == (22, 2, -2, 3)
    assert [V+edge(i) for i in range(1, 4)] == [1, 10, 19]
    assert change(-5, -9, 1, -3, 4) == (3, -2, -4, 4)
    assert change(-8, -10, 0, -4, 4) == (-2, -2, -4, 2)
    assert V+star(2, 1, 2) == 5
    assert [V+star(3, i, 1) for i in (1, 2)] == [14, 23]
    assert change(-7, -11, 1, -4, 4) == (16, 0, -3, 4)
    assert U+star(1, 2, 0, 0) == 68 and 68-57 == 11
    # 8
    assert J+star(3, 2, 1)-5 == 19
    assert V+star(3, 4, 2) == 3
    assert V+star(2, 2, 2) == 14
    assert S+f(-4, -5, 0, -2, -5) == -1
    assert S+f(-8, -8, 0, -4) == 59 < 68
    T = [S+f(-7, -9, b-1, -4) for b in (1, 2, 3)]
    assert T == [68, 77, 86] and T[-1]-38 < 57
    assert [T[0]+star(2, b, 0, 0) for b in range(1, 5)] == [-27, -18, -9, 0]
    assert [T[0]+star(1, b, 0, 0) for b in range(1, 4)] == [2, 11, 20]
    assert change(-8, -10, 1, -4, 1) == (4, -1, -2, 2)
    assert 11-5-1 == 5
    # 9
    assert -1+f(-3, -6, 0, -2, 1) == 6
    assert f(-3, -6, 0, -2, -9) == -3
    print("k=8 h=7 integer estimates PASS", J, U, V, T)

def alloc(a,b):
    for S in combinations(range(4),2):
        T=set(range(4))-set(S)
        if (all(a[j] for j in S) and all(b[j] for j in T)
            and any(b[j]>=2 for j in T)):
            return True
    return False

def assignments():
    failures=[]
    count=0
    for r in (1,2):
        for q in combinations_with_replacement(range(3),3):
            a=(r,)+q
            if 3<=sum(a)<=6:
                count+=1
                b=tuple(n-x for n,x in zip((3,2,2,2),a))
                if not alloc(a,b):
                    failures.append(a)
    assert failures==[(2,1,1,1),(2,1,1,2)]
    print("Section 5.3", count, "patterns, residuals", failures)
    failures=[]
    count=0
    for r in (1,2):
        for q in combinations_with_replacement(range(3),2):
            for j in range(3):
                a=(r,)+q+(j,)
                if sum(a)<=5:
                    count+=1
                    b=tuple(n-x for n,x in zip((3,2,2,3),a))
                    if not alloc(a,b):
                        failures.append(a)
    assert failures==[(1,0,0,0),(2,0,0,0)]
    print("Section 7.3",count,"patterns, residuals",failures)

def interfaces():
    # Section 7.1. All possible pairings on the opposite arms.
    for c, d in ('CD', 'DC'):
        edges = list(map(set, ('pqr', 'qAB', 'rCD', 'sA'+c, 'sB'+d)))
        def adjacent(a, b):
            return any(a in e and b in e for e in edges)
        for v in 'qrsABCD':
            L, R = [e - {v} for e in edges if v in e]
            assert not (L & R)
            assert any(adjacent(a, b) or
                       any(adjacent(a, w) and adjacent(b, w)
                           for w in set("pqrsABCD") - {a, b, v})
                       for a, b in product(L, R))
    # Section 8.3. The four-cycle case has a unique occurrence.
    patterns = [w for w in product(range(4), repeat=4)
                if len(set(w)) >= 3 and all(w[j] != w[j-1] for j in range(4))]
    assert len(patterns) == 72
    assert all(any(w.count(a) == 1 for a in w) for w in patterns)
    # For a pair of adjacent long-cycle windows, each central symbol
    # disappears (three occurrences) or occurs twice as the only repeat.
    def admissible(w):
        return w.count(w[2]) == 3 or (w.count(w[2]) == 2 and len(set(w)) == 4)
    pairs = [w for w in product(range(6), repeat=6)
             if all(w[j] != w[j-1] for j in range(1, 6))
             and admissible(w[:5]) and admissible(w[1:])]
    assert pairs and all(w[2] != w[4] or w[2] == w[0] for w in pairs)
    print("Split contacts and adjacent windows PASS", len(patterns), len(pairs))

if __name__ == "__main__":
    small()
    numerics()
    assignments()
    interfaces()
