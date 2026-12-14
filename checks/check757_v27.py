"""Erdos 757, draft 27. All arithmetic is integral or rational. Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from functools import lru_cache

if not __debug__:
    raise SystemExit("Run without -O.")


def triples(a):
    """Check all unordered pairs of distinct entries and linearity. Keep the midpoint first."""
    idx = {x: i for i, x in enumerate(a)}
    assert len(idx) == len(a)
    seen = set()
    E, pairs = set(), set()
    for i, j in combinations(range(len(a)), 2):
        t = a[i]+a[j]
        assert t not in seen
        seen.add(t)
        if t % 2 or t//2 not in idx:
            continue
        v = idx[t//2]
        assert v not in (i, j)
        E.add((v, i, j))
        for p in combinations(sorted((i, j, v)), 2):
            assert p not in pairs
            pairs.add(p)
    return E


def seq(n):
    a = [0, 11, 13]
    while len(a) < n:
        a.append(2*a[-2]-a[-3])
    return a[:n]


def chain(n):
    return {(0, 4, 8)} | {(j+1, j, j+3) for j in range(n-3)}


def long_enough(g, Q):
    # phi**g = u*phi+v, phi=(1+sqrt(5))/2.
    u, v = 0, 1
    for _ in range(g):
        u, v = u+v, u
    d = 2*528*Q*Q-u-2*v
    return d < 0 or 5*u*u > d*d


def gap(Q):
    g = 1
    while not long_enough(g, Q):
        g += 1
    return g


def weights(a):
    """Solve the midpoint system on non-roots by Gauss-Jordan elimination."""
    E = triples(a)
    e = {v: (x, y) for v,x,y in E}
    assert len(e) == len(E)
    n = len(a)
    roots = [i for i in range(n) if i not in e]
    inside = sorted(e)
    m = len(inside)
    z = []
    for i in inside:
        x,y = e[i]
        z.append([F(2*(i==v)-(v in (x,y))) for v in inside]+[F(v in (x,y)) for v in roots])
    for i in range(m):
        j = next(j for j in range(i,m) if z[j][i])
        z[i], z[j] = z[j], z[i]
        z[i] = [x/z[i][i] for x in z[i]]
        for j in range(m):
            if i != j and z[j][i]:
                z[j] = [x-z[j][i]*y for x,y in zip(z[j],z[i])]
    W = {r: [F(r==v) for v in roots] for r in roots}
    for i, row in zip(inside, z):
        W[i] = row[m:]
    assert all(min(W[i])>=0 and sum(W[i])==1 for i in W)
    assert all(sum(w*a[j] for w,j in zip(W[i], roots))==a[i] for i in W)
    Q = lcm(*(w.denominator for row in W.values() for w in row))
    assert Q <= 2**m
    return roots, [[int(w*Q) for w in W[i]] for i in range(n)], Q, E


def expected(E, idx):
    return {(idx[v],min(idx[x],idx[y]),max(idx[x],idx[y])) for v,x,y in E}


A = [0, 9, 11, 13, 18, 25]
B0 = [143, 0, 226, 166, 124, 162, 62, 106, 114, 98, 134]


def stripped(a):
    roots, W, Q, E = weights(a)
    d, n = len(roots), len(a)
    L = 4*gap(Q)
    assert d >= 2
    # In one cell put two copies close only at their very first slots.
    slots = [[0]+[(L+1)*j for j in range(2,d+1)],
             [1]+[(L+1)*j for j in range(d+1,2*d)]]
    width = slots[-1][-1]+1
    U = slots+[[p+width for p in row] for row in slots]
    for r in U:
        assert all(abs(i-j) > L for i,j in combinations(r, 2))
    assert all(sum(abs(i-j)<=L for i in r for j in s)<=1 for r,s in combinations(U,2))
    # All other slots are one-point rows.
    z = seq(width*2)
    X = [Q*x for x in z]
    edges = chain(len(z))
    for r in U:
        t = []
        for i in range(n):
            y = sum(w*z[j] for w,j in zip(W[i],r))
            if i in roots:
                t.append(r[roots.index(i)])
                assert y == X[t[-1]]
            else:
                t.append(len(X))
                X.append(y)
        edges.update(expected(E, t))
    assert triples(X) == edges and len(edges) == len(X)-2
    print('decorated sequence: base n, denominator, cell width, total n,m =',
          n, Q, width, len(X), len(edges))


def grid():
    # Three families of disjoint lines in a 3 by 3 array. Lines meet in at most one cell.
    roots, W, Q, E = weights(A)
    assert len(roots)==3
    Z = [0,1,2]
    H = triples(Z)
    X, edges, cells = [], set(), {}
    base = 10*Q+1
    for i,j in product(range(3), repeat=2):
        ids = [i,3+j,6+(i+j)%3]
        loc = [j,i,i]
        P = []
        for col,(l,t) in enumerate(zip(ids,loc)):
            P.append(base**(2*l)+Z[t]*base**(2*l+1))
            assert (l,t) not in cells
            cells[l,t] = len(X)+roots[col]
        edges.update(expected(E,list(range(len(X),len(X)+len(A)))))
        X.extend(sum(w*y for w,y in zip(row,P)) for row in W)
    for i in range(9):
        edges.update(expected(H,[cells[i,t] for t in range(3)]))
    assert triples(X) == edges and (len(X),len(edges)) == (54,36)
    print('line product (n,m) =', len(X),len(edges))


def host():
    # Three levels of the public 11-point construction, verified here directly.
    O = {0,49,75,83,98,101,117,119,121,159,269}
    Z = {F(x) for x in O}
    for _ in range(2):
        Z = {F(x) for x in O} | {101+F(18,269)*x for x in Z}
    Y = sorted(int(x*269**2) for x in Z)
    assert all((x*269**2).denominator == 1 for x in Z)
    E = sorted(triples(Y))
    inc = [sum(1<<i for i,e in enumerate(E) if v in e) for v in range(len(Y))]
    @lru_cache(None)
    def opt(mask):
        if mask==0:
            return 0
        u = (mask & -mask).bit_length()-1
        return 1+min(opt(mask & ~inc[x]) for x in E[u])
    t = opt((1<<len(E))-1)
    assert (len(Y),len(E),t)==(29,27,12)
    assert 29**2*F(1,2) - F(3,2)*29*(4*29-9*12) == F(145,2)
    print('three-root test host (n,m,tau) =', len(Y),len(E),t)


def state(v):
    a,b,c=v
    if a+b==0:
        return 0 if not c else 1
    if c:
        return 3
    return 2 if b else 4


def ok(i,x):
    a,b,c=x[:3]
    return bool([a and b, a, a or c, True, b and (a or c)][i])


def transfer():
    # Check the transition table against all crossing triples, then enumerate bare cells.
    for x,y in product(list(product(range(2),repeat=3)),repeat=2):
        u=x+y
        assert ok(state(x),y)==all(u[j] or u[j+1] or u[j+3] for j in range(3))
    for w in range(4,13):
        a=[[10**8]*5 for _ in range(5)]
        for x in product(range(2), repeat=w):
            if not all(x[j] or x[j+1] or x[j+3] for j in range(w-3)):
                continue
            j=state(x[-3:])
            for i in range(5):
                if ok(i,x):
                    a[i][j]=min(a[i][j],9*sum(x)-4*w)
        def value(c):
            return sum(a[i][j] for i,j in zip(c,c[1:]+c[:1]))
        costs = [min(value(c) for c in product(range(5), repeat=k)) for k in range(1,6)]
        assert min(F(y,k) for k,y in enumerate(costs,1)) == F(-2*w,5)
        if w==4:
            assert costs == [2,4,-3,-1,-8]
            print("bare cell width 4, debts =", costs)
    print('all eight boundary assignments and five states confirmed')


def local_costs():
    # Condition on old-label hits. Entries of 'labels' index old labels.
    def expected2(labels, groups):
        t = 1+max(v for row in labels for v in row)
        tot = 0
        for old in product(range(2), repeat=t):
            rest = {i for i,row in enumerate(labels) if not any(old[x] for x in row)}
            opt = min(k for k in range(len(labels)+1)
                      if any(rest<=set().union(*U) for U in combinations(groups,k)))
            tot += opt*2**sum(old)*3**(t-sum(old))
        return F(tot,5**t)
    g2 = [{0,1}]
    g3 = [{0,1},{1,2}]
    p = expected2([[0],[1]],g2)
    t = expected2([[0],[1],[2]],g3)
    same = expected2([[0],[1],[0]],g3+[{0,2}])
    term = expected2([[0],[1,2]],g2)
    assert (p,t,same,term) == (F(21,25), F(162,125), F(6,5), F(93,125))
    assert max(p/2,t/3,same/3,term/2,F(9,25),F(3,10)) == F(54,125)
    assert F(4)-9*(F(2,5)+F(6,5*56))==F(29,140)>F(1,5)
    for phase in range(5):
        hit = lambda x: (x-phase)%5 in (0,1)
        assert all(hit(i) or hit(i+1) or hit(i+3) for i in range(5))
    assert sum(all((i-a)%5>1 for i in (0,4,8)) for a in range(5)) == 1
    print("local mean costs:", p,t,same,term)


def large_cover():
    """Return actual anchor numbers selected for the 8451-row example.
    Anchor indices are 0..2*k-1. Midpoints are given 2*k..3*k-1 in row order.
    """
    s=65
    k=2*s*s+1
    L=64
    P=2*k
    mate={}
    intervals=[]
    for i in range(k):
        j=k+(s*i)%k
        mate[i]=j
        mate[j]=i
        intervals.append((i,j))
        assert j-i>L
    assert len(mate)==P
    S=set()
    # Minimise the conditional expectation at each block (all values scaled by 5).
    for lo in range(0,P,L):
        hi=min(lo+L,P)
        def added(a):
            return {x for x in range(lo,hi) if (x-a)%5 in (0,1)}
        def key(a):
            U=added(a)
            v=5*len(U)
            if hi<P:
                v+=5*len({hi-1,hi-2}-U)
            if lo==0 and not U.intersection({0,4,8}):
                v+=5
            for i in range(lo,hi):
                if i in U:
                    continue
                t=mate[i]
                if t<lo:
                    v+=5*int(t not in S)
                else:
                    assert t>=hi
                    v+=3
            return v
        S.update(added(min(range(5),key=key)))
    C=set(S)
    for hi in range(L,P,L):
        C.update([hi-1,hi-2])
    if not C.intersection({0,4,8}):
        C.add(0)
    for i,(u,v) in enumerate(intervals):
        if u not in C and v not in C:
            C.add(u)
    assert all(C.intersection(e) for e in chain(P))
    assert all(C.intersection({i,u,v}) for i,(u,v) in enumerate(intervals,P))
    assert 400*len(C) <= 479*k+80
    print("explicit cover: n,m,|C|,n-|C| =",3*k,3*k-2,len(C),3*k-len(C))
    return C


if __name__ == '__main__':
    assert gap(1)==14 and gap(2)==16
    assert triples(seq(53))==chain(53)
    assert triples(seq(360))==chain(360)
    print('integer sequence checked to 53 (proof) and 360 (test)')
    stripped(A)
    stripped(B0)
    grid()
    host()
    transfer()
    local_costs()
    large_cover()
    print('DRAFT 27 CHECKS PASSED')
