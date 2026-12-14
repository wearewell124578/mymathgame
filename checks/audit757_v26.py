"""Independent checks for draft 26. Python 3.10+. No third party packages."""
from itertools import combinations
from fractions import Fraction as Q
from math import comb, gcd

if not __debug__:
    raise SystemExit("Use Python without -O.")


def all_six():
    # Test the connected-component estimate simultaneously on all edge subsets.
    # Vertices can be isolated. tau is computed by hitting one fixed edge first.
    triples = list(combinations(range(6), 3))
    m = len(triples)
    hit = [sum(1 << j for j,e in enumerate(triples) if i in e) for i in range(6)]
    meets = [hit[x] | hit[y] | hit[z] for x,y,z in triples]
    # Two distinct components on six points have to be two disjoint triples.
    T = bytearray(1 << m)
    equal = 0
    for mask in range(1,1 << m):
        j = (mask & -mask).bit_length()-1
        x,y,z = triples[j]
        T[mask] = 1+min(T[mask & ~hit[x]], T[mask & ~hit[y]], T[mask & ~hit[z]])
        v = sum(bool(h & mask) for h in hit)
        c = 1 + bool(mask & ~meets[j] and mask.bit_count() == 2)
        slack = v+2*mask.bit_count()+c-6*T[mask]
        assert slack >= 0
        equal += (slack == 0)
    print("nonempty triple systems on six labelled vertices:",(1 << m)-1,"tight:",equal)


def local_arithmetic():
    cnt = 0
    for j in range(3, 60):
        for k in range(2*j+1):
            for i in range(2*j-k+1):
                for b in range(min(5,5*k+1)):
                    if k+4 <= 2*j+i+b:
                        continue
                    # If every cheap component meets at least two cut edges.
                    if 2*k - b//2 + i <= 2*j:
                        assert (j,k,i,b) == (3,3,0,0)
                        cnt += 1
    assert cnt == 1
    print("recursion remaining numerical case: degree=3, components=3, no slack")


def time_rule():
    # Integrate expanded powers of (1-q^2)^a. Polynomial stored by degree.
    def integrate(p, a):
        result = {1: Q(1)}
        power = {0: Q(1)}
        for j in range(1, 2*a+1):
            nxt = {}
            for b,x in power.items():
                for c,y in p.items():
                    nxt[b+c] = nxt.get(b+c,0)+x*y
            power = nxt
            if j % 2:
                continue
            for deg,x in power.items():
                result[deg+1] = result.get(deg+1,0)+(-1)**(j//2)*comb(a,j//2)*x/(deg+1)
        return result
    p = {1: Q(1)}
    for a in (2,2,3):
        p = integrate(p, a)
    y = sum(p.values())
    assert max(p) == 127 and y > Q(139,250)
    assert y*10**12//1 == 556035491509
    print("second expansion: integral confirmed")


def audit_cycles(raw=False):
    # Count non-backtracking closed walks in a four-layer incidence graph.
    # In a simple graph the least positive length of such a walk is its girth.
    k = 23
    graph = {}
    def link(e, v):
        graph.setdefault(e,set()).add(v)
        graph.setdefault(v,set()).add(e)
    for r in range(4):
        for j in range(k):
            if not raw and j == 6:
                continue
            edge = (r,j,1)
            for y in ([0,1,6] if not j and not raw else [j,(j+1)%k]):
                link(edge,(r,y,0))
            if j not in (0,6) and r:
                link(edge,(r-1,(3+7*j)%k,0))
    assert max(map(len,graph.values())) == 3
    first = 13
    for start in graph:
        walk = {(start,v) for v in graph[start]}
        for d in range(2,13):
            walk = {(v,w) for u,v in walk for w in graph[v] if w != u}
            if any(z == start for _,z in walk):
                first = min(first,d)
                break
    assert first == 12
    print("independent four-layer nonbacktracking test: girth", first)


def tail_checks():
    # Compute the cyclic weighted sum by shifts, starting at the opposite end.
    k = 23
    N = 2**k-1
    def weight(t):
        x = 0
        for y in t:
            x = x+x+y
        return x
    mask = [i for i in range(k) if i not in (0,6)]
    A = [0]*k
    A[0], A[6] = 452, 332
    for j,i in enumerate(mask):
        A[i] = 143*(j % 2)
    B = [143*pow(2,(7*i+3)%k,N) for i in range(k)]
    B[0], B[6] = -83*8,-23*8
    C = [0]*k
    C[0],C[6] = 226,166
    assert gcd(weight(A),N) == gcd(weight(B),N) == 1
    assert gcd(226*N-weight(C[3:]+C[:3]),143) == 1
    for s in range(1,1001):
        n,u = 32*s+3,23*s+3
        assert 9*(5*s+3+Q(139,250)*(23*s-2))-5*n == 2+Q(23*s-2,250)
        if s>=5:
            assert 13*u+15*2-15*(21*s+1)-6 < 0
    print("modular units and formula for family confirmed")


if __name__ == "__main__":
    all_six()
    local_arithmetic()
    time_rule()
    audit_cycles()
    audit_cycles(raw=True)
    tail_checks()
    print("DRAFT 26 ALTERNATE CHECKS PASSED")
