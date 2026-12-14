"""Erdos #757 v37, finite tests for the root-to-midpoint construction.
Python 3.10+, standard library. Run without -O. Indices denote point labels.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm

if not __debug__:
    raise RuntimeError("Run without -O")


def check_set(values):
    """Distinct sums on distinct pairs, oriented APs, and linearity."""
    doubles = {2*t: i for i,t in enumerate(values)}
    assert len(doubles) == len(values)
    sums, edges, pairs = set(), set(), set()
    for i,j in combinations(range(len(values)),2):
        s = values[i]+values[j]
        assert s not in sums
        sums.add(s)
        if s in doubles:
            k = doubles[s]
            assert k not in (i,j)
            e = (i,j,k)
            for a,b in combinations(sorted(e),2):
                assert (a,b) not in pairs
                pairs.add((a,b))
            edges.add(e)
    assert len({k for i,j,k in edges}) == len(edges)
    return edges


def integerize(N, E):
    """Solve for the harmonic coordinate matrix by exact row operations."""
    mids = {k:(a,b) for a,b,k in E}
    assert len(mids) == len(E)
    order = sorted(mids)+sorted(set(range(N))-set(mids))
    d = N-len(mids)
    assert d >= 2
    # Rows express 2*mid-left-right=0, in the order [unknowns | roots].
    rows = []
    for k in sorted(mids):
        a,b = mids[k]
        row = [Q(0)]*N
        row[order.index(k)] = Q(2)
        row[order.index(a)] = row[order.index(b)] = Q(-1)
        rows.append(row)
    for j in range(N-d):
        pivot = next(i for i in range(j,N-d) if rows[i][j])
        rows[pivot],rows[j] = rows[j],rows[pivot]
        c = rows[j][j]
        support = [k for k in range(j,N) if rows[j][k]]
        for k in support:
            rows[j][k] /= c
        for i,row in enumerate(rows):
            if i == j or not row[j]:
                continue
            c = row[j]
            for k in support:
                row[k] -= c*rows[j][k]
    vec = [None]*N
    for i,k in enumerate(order):
        if i < N-d:
            vec[k] = [-x for x in rows[i][-d:]]
        else:
            vec[k] = [Q(i-(N-d)==j) for j in range(d)]
        assert min(vec[k]) >= 0 and sum(vec[k]) == 1
    den = lcm(*(a.denominator for v in vec for a in v))
    base = 2*den+1
    values = [sum(int(den*a)*base**j for j,a in enumerate(v)) for v in vec]
    assert check_set(values) == E
    return values


def construct(A,x,y,z):
    E = check_set(A)
    n = len(A)
    assert len({x,y,z}) == 3
    assert not {x,y} & {k for i,j,k in E}
    parent = list(range(30*n))

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    def join(a,b):
        a,b = find(a),find(b)
        assert a != b
        parent[a] = b

    def point(g,i,r):
        return (5*g+i)*n+r

    others = [[h for h in range(6) if h != g] for g in range(6)]
    for g in range(6):
        for i in range(5):
            join(point(g,i,z),point(g,(i+1)%5,x))
    for g,h in combinations(range(6),2):
        join(point(g,others[g].index(h),y),point(h,others[h].index(g),y))
    ids = {v:i for i,v in enumerate(sorted({find(a) for a in parent}))}
    N = len(ids)
    assert N == 30*n-45
    charge = [0]*N
    expected = set()
    for f in range(30):
        idx = [ids[find(f*n+r)] for r in range(n)]
        assert len(set(idx)) == n
        for r,k in enumerate(idx):
            charge[k] += 1 if r in (x,y,z) else 2
        for i,j,k in E:
            a,b = sorted([idx[i],idx[j]])
            expected.add((a,b,idx[k]))
    assert len(expected) == 30*len(E) and set(charge) == {2}
    B = integerize(N,expected)
    assert len(B) == N
    print("n,m,ports => size,APs,max bits",n,len(E),(x,y,z),N,len(expected),max(B).bit_length())


def prices(A):
    n = len(A)
    E = check_set(A)
    I = {k for i,j,k in E}
    R = set(range(n))-I
    masks = [sum(1<<v for v in e) for e in E]
    covers = [s for s in range(1<<n) if all(s & e for e in masks)]
    tau = min(map(int.bit_count,covers))
    D = 4*n-9*tau
    count = 0
    for x,y in product(R,repeat=2):
        if x == y:
            continue
        for z in set(range(n))-{x,y}:
            count += 1
            trio = (1<<x)|(1<<y)|(1<<z)
            J = max((s&trio).bit_count()-2*(s.bit_count()-tau) for s in covers)
            half = min(2*s.bit_count()-(s&trio).bit_count() for s in covers)
            twice_Dw = 4*(2*n-3)-9*half
            assert twice_Dw == 2*D-12+9*J
            most = max((s&trio).bit_count() for s in covers if s.bit_count()==tau)
            all_extra = any(s.bit_count()==tau+1 and (s&trio)==trio for s in covers)
            assert D >= 0
            assert (twice_Dw < 0) == ((D<=1 and most<=1) or
                                      (2<=D<=5 and most==0 and not all_extra))
            if z in I:
                # A direct grid test for the maximum at half-integral prices.
                forms = {((s&~trio).bit_count(),(s>>x)&1,(s>>y)&1,(s>>z)&1) for s in covers}
                def deficit(i,j):
                    cost = min(10*a+i*b+j*c+(10-i)*d for a,b,c,d in forms)
                    return 9*cost-4*(10*(n-2)+j)
                assert max(deficit(i,j) for i,j in product(range(11),repeat=2)) == \
                       max(deficit(i,j) for i,j in product((0,5,10),repeat=2))
    print("ordered price tests",count)


if __name__ == "__main__":
    triangle = (0,1,2)
    fork = (0,1,2,5,10)
    eleven = (0,49,75,83,98,101,117,119,121,159,269)
    for A in (triangle,fork,eleven):
        prices(A)
    for data in [(triangle,0,2,1),(fork,0,2,4),(fork,2,0,3),
                 (fork,0,4,1),(eleven,0,10,5),(eleven,10,0,1)]:
        construct(*data)
    print("v37 finite root-to-midpoint checks PASS")
