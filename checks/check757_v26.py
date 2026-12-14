"""Checks for Erdős #757, draft 26. Python >=3.10, no packages. Run without -O."""
from collections import deque
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import gcd

if not __debug__:
    raise SystemExit("Use Python without -O.")

TEMPLATES = [
    ([143,0,226,166,124,162,62,106,114,98,134], [2,3]),
    ([119,0,208,178,76,162,152,148,116,156,134], [2,3]),
    ([124,136,112,96,68,176,90,0,48,228,107], [7,8]),
    ([94,136,52,104,168,68,114,0,60,242,81], [6,8]),
    ([94,112,76,80,144,56,66,0,72,194,75], [7,8]),
    ([74,108,40,64,152,80,54,0,96,230,77], [6,7]),
    ([42,41,43,61,21,117,80,65,89,0,192], [7,8]),
    ([88,104,72,44,164,100,0,102,36,240,95], [6,8]),
    ([38,24,52,48,0,104,58,160,64,19,282], [6,8]),
    ([74,56,92,52,28,60,30,132,0,51,190], [6,8]),
    ([106,125,87,53,153,89,97,88,121,0,200], [6,7]),
    ([38,37,39,19,105,55,59,80,71,0,172], [6,7]),
    ([106,128,80,176,108,88,84,54,0,246,107], [7,8]),
    ([94,140,104,176,96,52,48,114,0,258,95], [6,8]),
    ([90,83,101,45,141,121,97,112,73,0,192], [6,8]),
]
K, M, N = 23, 143, 2**23-1
X = TEMPLATES[0][0]
B = {tuple(map(int, w.split())) for w in
     ("0 4 5", "1 4 6", "2 3 7", "2 5 9", "3 6 8", "4 8 10",
      "5 7 10", "6 9 10", "7 8 9")}


def check_ap(A):
    """Check linearity, weak Sidon and all progression triples exactly."""
    idx = {a: i for i, a in enumerate(A)}
    assert len(A) == len(idx)
    sums, edges, pairs = set(), set(), set()
    for a, b in combinations(A, 2):
        s = a+b
        assert s not in sums
        sums.add(s)
        if s % 2 == 0 and s//2 in idx:
            e = tuple(sorted((idx[a], idx[b], idx[s//2])))
            for p in combinations(e, 2):
                assert p not in pairs
                pairs.add(p)
            edges.add(e)
    return edges


def templates():
    for i, (A, out) in enumerate(TEMPLATES):
        edges = check_ap(A)
        assert len(edges) == 9
        for x in out:
            assert any(all(set(e).intersection(c) for e in edges)
                       for c in combinations(range(11), 4) if x in c)
        if i == 0:
            assert edges == B
        if i in (0, 1):
            assert [sum(j in e for e in edges) for j in range(11)] == [1,1,2,2]+[3]*7
            isos = 0
            for p in permutations(range(2)):
                for q in permutations((2,3)):
                    for r in permutations(range(4,11)):
                        w = p+q+r
                        if all(tuple(sorted(w[x] for x in e)) in B for e in edges):
                            isos += 1
            assert isos == (1 if i == 0 else 0)
        else:
            assert any(sum(j in e for e in edges) >= 4 for j in range(11))
    sizes = []
    for b in range(1, 9):
        for F in combinations(B, b):
            assert len(set().union(*F)-{0,1}) >= b+1
            if b <= 5:
                assert len(set().union(*F)-{0,1,2,3}) >= b
                assert 5*len(set().union(*F)-{0,1}) >= 7*b
        sizes.append(tuple(min(len(set().union(*F)-set(range(j))) for F in combinations(B,b)) for j in (2,4)))
    print("local minima", sizes)
    print("15 templates, 30 port witnesses, 510 proper nonempty subsets OK")


def mul(a, b):
    c = [Q(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def integral(a):
    return [Q(0)] + [x/(i+1) for i, x in enumerate(a)]


def one_minus_square(p):
    q = [-x for x in mul(p, p)]
    q[0] += 1
    return q


def clocks():
    u = [Q(0), Q(1)]
    for _ in range(2):
        q = one_minus_square(u)
        u = integral(mul(q, q))
    assert len(u) == 22
    q = one_minus_square(u)
    p = sum(integral(mul(q, mul(q, q))))
    assert p > Q(139, 250)
    assert 556035491509 < 10**12*p < 556035491510
    print("probability times 10^12, rounded down:", 10**12*p//1)


def label(i):
    return (7*i+3) % K


def modular():
    new = X[2:]
    assert gcd(M, N) == 1 and len({x % M for x in [0]+new}) == 10
    assert {x+y for x in new for y in new if (x+y) % M == 0} == {2*M}
    assert {x+y-z for x in new for y in new for z in new if (x+y-z) % M == 0} <= {0, 2*M}
    t = [0]+[2**i for i in range(K)]
    sums = {}
    for i, x in enumerate(t):
        for y in t[i:]:
            sums.setdefault((x+y) % N, []).append((x,y))
    assert {k: set(v) for k,v in sums.items() if len(v)>1} == {
        2*x % N: {(x,x), (0,2*x % N)} for x in t[1:]}
    assert {label(i) for i in range(K) if i not in (0,6)} == set(range(K))-{3,22}
    def special(i):
        return 226 if i == 0 else 166 if i == 6 else 0
    first, repeat, other = 0, 0, 0
    for i in range(K):
        x = special(i)
        a = 2**(22-i)
        first += a*(2*x if x else M*(other % 2))
        repeat += a*((M-x)*8 if x else M*2**label(i))
        other += int(x == 0)
    gap = 226*N - sum(2**(22-(i-3) % K)*special(i) for i in (0,6))
    assert (first % N, repeat % N, gap % M) == (5723633, 31862, 56)
    assert gcd(first, N) == gcd(repeat, N) == gcd(gap, M) == 1
    print("modular checks", first % N, repeat % N, gap % M)


def projected(count=3, raw=False):
    edges = []
    for l in range(count):
        t = l*K
        if not raw:
            edges.append([t, t+1, t+6])
        for i in range(K):
            if i in (0,6):
                if raw:
                    edges.append([t+i, t+(i+1) % K])
                continue
            e = [t+i, t+(i+1) % K]
            if l:
                e.append(t-K+label(i))
            edges.append(e)
    return edges


def check_girth(raw=False):
    # Keep the two top endpoints even for ordinary edges at the bottom
    # of a three-layer window. A cycle may use them without its old label.
    edges = projected(raw=raw)
    n = 3*K
    graph = [[] for _ in range(n+len(edges))]
    for j,e in enumerate(edges, n):
        for v in e:
            graph[v].append(j)
            graph[j].append(v)
    assert max(map(len, graph)) == 3
    girth = 10**9
    for start in range(len(graph)):
        d = {start: 0}
        pred = {start: None}
        todo = deque([start])
        while todo:
            u = todo.popleft()
            for v in graph[u]:
                if v not in d:
                    d[v] = 1+d[u]
                    pred[v] = u
                    todo.append(v)
                elif pred[u] != v:
                    girth = min(girth, d[u]+d[v]+1)
    assert girth == 12
    print("incidence window", n, len(edges), "girth", girth)



def periodic():
    # A concrete transversal for the example. The level numbers are zero-based.
    W = {0, 2, 4, 8, 12, 15, 18, 20}
    local = {3, 4, 5, 9}
    assert all(local.intersection(e) for e in B)
    gap = [i for i in range(K) if i != 6 and not W.intersection({i, (i+1) % K})]
    assert gap == [5, 9, 10, 13, 16, 21]
    assert [label(i) for i in gap] == [15, 20, 4, 2, 0, 12]
    assert all(label(i) in W for i in gap)
    # A six-vertex obstruction to the use of the girth-only estimate everywhere.
    assert check_ap([0, 9, 11, 13, 18, 25]) == {(1,2,3),(2,4,5),(0,1,4)}
    print("periodic cover and six-point obstruction OK")
    return W, local


def generate(depth):
    """Integer coordinates with a common denominator, recalculated every step."""
    A = [0,1,2]
    W, local = periodic()
    transversal = {0, 1}
    L, R = 0, 2
    E = {(0,1,2)}
    last = None
    for step in range(depth):
        assert A[R] == max(A) and gcd(M, A[R]-A[L]) == 1
        pos = [R,L]+list(range(len(A),len(A)+9))
        block = [A[L]*M+(A[R]-A[L])*x for x in X]
        A = [x*M for x in A]+block[2:]
        E.update(tuple(sorted(pos[j] for j in e)) for e in B)
        j = 0
        items = []
        for i in range(K):
            if i == 0 or i == 6:
                v = pos[2 if i == 0 else 3]
            else:
                v = j % 2 if last is None else last+label(i)
                j += 1
            items.append(v)
        t = len(A)
        Y = [sum(2**(K-1-h)*A[items[(h+i) % K]] for h in range(K)) for i in range(K)]
        assert gcd(Y[0],N) == 1
        A = [x*N for x in A]+Y
        for i,v in enumerate(items):
            assert A[v]+Y[(i+1) % K] == 2*Y[i]
            E.add(tuple(sorted((v,t+i,t+(i+1) % K))))
        transversal.update(pos[i] for i in local)
        transversal.update(t+i for i in W)
        assert len(transversal) == 12*(step+1)+2 and all(transversal.intersection(e) for e in E)
        last, L, R = t, t+3, pos[2]
        assert len(A) == 32*(step+1)+3 and len(E) == len(A)-2
        assert check_ap(A) == E
    print("direct integer examples, depths 1 through",depth,"last (n,m)",len(A),len(E))
    return A


if __name__ == "__main__":
    templates()
    clocks()
    modular()
    check_girth()
    check_girth(raw=True)
    generate(12)
    print("DRAFT 26 CHECKS PASSED")
