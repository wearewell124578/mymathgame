"""Integer certificates for the star theorem and mixed prism. Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb

if not __debug__:
    raise SystemExit("Do not disable assertions")


def arithmetic_exclusion():
    # A row-space test, using fraction-free elementary row operations.
    E = ((0,1,2),(0,3,6),(1,4,7),(2,5,8),(9,3,7),(9,4,8),(9,5,6))
    counts = [0, 0]
    for middles in product(*E):
        if len(set(middles)) < len(E):
            continue
        M = [[-2 if j == m else int(j in e) for j in range(10)]
             for m, e in zip(middles, E)]
        piv = []
        for j in range(10):
            r = len(piv)
            k = next((k for k in range(r, len(M)) if M[k][j]), None)
            if k is None:
                continue
            M[r], M[k] = M[k], M[r]
            for i in range(len(M)):
                if i != r and M[i][j]:
                    M[i] = [M[r][j]*x-M[i][j]*y for x,y in zip(M[i],M[r])]
            piv.append(j)
        free = [j for j in range(10) if j not in piv]
        V = [tuple(int(i == j) for j in free) for i in range(10)]
        for i,j in enumerate(piv):
            V[j] = tuple(-F(M[i][k], M[i][j]) for k in free)
        if len(set(V)) < 10:
            counts[0] += 1
        else:
            assert len({add(u,v) for u,v in combinations(V,2)}) < 45
            counts[1] += 1
    assert counts == [30, 252]
    print("Ten-point exclusion:", counts)


def local_pair():
    # At each root give its three edges the names A, B, C.
    # Orders 0/1/2 on a local edge are own, opposite, leaf.
    # The shared edge is 0; other edges have distinct names.
    def side(right, names, bit, tail):
        def slot(i,j):
            if i == 0 and right and j != 2:
                j = 1-j
            return 3*i+j
        A,B,C = names
        return [(slot(A,1),slot(B,1+bit)), (slot(A,2),slot(B,2-bit)),
                (slot(A,0),slot(C,tail))]
    ctr = Counter()
    triangle = Counter()
    for i,j,u,v,s,t in product(range(3), range(3), range(2), range(2),
                               (1,2), (1,2)):
        if i == j == 2:
            continue
        left = [1,2]
        left.insert(i,0)
        right = [3,4]
        right.insert(j,0)
        arms = side(False,left,u,s)+side(True,right,v,t)
        use = Counter(a for arm in arms for a in arm)
        if any(n > 1+(a%3 == 2) for a,n in use.items()):
            continue
        ctr['ABC'[i]+'ABC'[j]] += 1
        def works(touch=None, diamond=False):
            for pair in combinations(range(3),2):
                for choices in product(range(4) if touch else range(3), repeat=4):
                    C = set(pair)|{3*k+c for k,c in enumerate(choices,1) if c!=3}
                    if not C & {0,3,6} or not C & {1,9,12}:
                        continue
                    if diamond and 1 not in choices:
                        continue
                    if touch:
                        a,b = touch
                        # An external vertex is hit on either incident edge (1),
                        # or does not lose both because one edge is unused (3).
                        ok = bool({choices[a-1],choices[b-1]} & {1,3})
                        if not ok:
                            continue
                    if all(C.intersection(e) for e in arms):
                        return True
            return False
        assert works(), (i,j,u,v,s,t)
        for a,b in product((1,2),(3,4)):
            if i==j==1 and a==left[0] and b==right[0]:
                continue
            assert works((a,b)), (i,j,u,v,s,t,a,b)
            triangle['ABC'[i]+'ABC'[j]] += 1
        assert works(diamond=True)
    assert set(ctr) == {'AC','CA','BB','BC','CB'}
    assert sum(ctr.values())==64 and sum(triangle.values())==240
    print("Eligible pairs by ordered type:", sorted(ctr.items()))
    print("With common neighbor:", sorted(triangle.items()))


D = 2246
I = (2,5,8,11,13,15)
O = (3,6,0,12,14,10)
J = tuple(i for i in range(17) if i not in I)
AP = [(0,1,2),(0,3,6),(1,4,7),(5,2,8),(4,10,11),(10,12,14),
      (13,11,15),(3,9,4),(9,6,7),(9,0,5),(10,16,1),(16,7,12),(16,14,13)]
T = [(1737,197,204,108), (1430,660,102,54), (1123,1123,0,0),
     (1364,284,391,207), (1092,504,425,225), (2246,0,0,0),
     (991,371,578,306), (754,348,748,396), (0,2246,0,0),
     (1228,394,408,216), (546,252,774,674), (0,0,1123,1123),
     (520,240,1058,428), (0,0,2246,0), (494,228,1342,182),
     (0,0,0,2246), (988,456,438,364)]
S = [T[i] for i in (6,0,14,10)]


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def scale(k,v):
    return tuple(k*x for x in v)


def act(v,m=S):
    return tuple(sum(a*b for a,b in zip(v,col)) for col in zip(*m))


def window():
    assert D == 2*1123 and all(1123%i for i in range(2,34))
    assert all(min(x) >= 0 and sum(x)==D for x in T)
    assert all(add(T[x],T[z])==scale(2,T[y]) for x,y,z in AP)
    assert all(act(T[i])==scale(D,T[o]) for i,o in zip(I,O))
    high = [act(scale(4,T[j])) for j in J]
    high.extend(act(x) for x in (scale(2,T[3]),scale(2,T[12]),add(T[3],T[12])))
    R = high+[scale(4*D,T[j]) for j in J]+[(0,)*4]
    assert len(high)==14 and len(R)==26
    buckets = {}
    for i,j in combinations_with_replacement(range(26),2):
        w = z = add(R[i],R[j])
        for _ in range(8):
            z = act(z)
        key = tuple(h % 1123**2 for h in z)
        buckets.setdefault(key, []).append((i<14,w))
    assert len(buckets)==326 and sum(map(len,buckets.values()))==351
    for group in buckets.values():
        if any(flag for flag,w in group):
            assert len({w for flag,w in group})==1
    print("Window:", len(R), 351, len(buckets))


def family(k, verify=True):
    """Return the explicit integer prism of k tiles, proving the finite tests."""
    assert k >= 2
    N = 4*D**k
    H = [tuple(N*int(i==j) for j in range(4)) for i in range(4)]
    coords = []
    E = set()
    centers = []
    for h in range(k):
        raw = [act(t,H) for t in T]
        assert all(x%D==0 for t in raw for x in t)
        X = [tuple(x//D for x in t) for t in raw]
        if h == 0:
            first = [X[i] for i in I]
            coords.extend(first)
        else:
            assert prev == [X[i] for i in I]
        coords.extend(X[i] for i in J)
        E.update(frozenset(X[i] for i in e) for e in AP)
        centers.extend((X[9],X[16]))
        prev = [X[i] for i in O]
        H = [X[i] for i in (6,0,14,10)]
    def mid(u,v):
        z = add(u,v)
        assert all(x%2==0 for x in z)
        w = tuple(x//2 for x in z)
        E.add(frozenset((u,w,v)))
        return w
    p,q = mid(first[2],prev[0]),mid(first[5],prev[3])
    coords.extend((p,q,mid(p,q)))
    assert len(coords)==11*k+9 and len(E)==11*k+5
    assert all(min(v)>=0 and sum(v)==N for v in coords)
    base = 2*N+1
    ints = [sum(t*base**i for i,t in enumerate(v)) for v in coords]
    if verify:
        assert len(set(ints))==len(ints)
        sums = {add(u,v):(u,v) for u,v in combinations(coords,2)}
        assert len(sums)==comb(len(coords),2)
        aps = {frozenset((*sums[scale(2,v)],v))
               for v in coords if scale(2,v) in sums}
        assert aps==E and all(len(e&f)<=1 for e,f in combinations(E,2))
        degree = Counter(x for e in E for x in e)
        assert max(degree.values())==3
        assert all(degree[x]==3 for x in centers)
        assert all(len(set(centers)&e)<=1 for e in E)
        assert {x for x in degree if degree[x]==3} <= {
            x for e in E if e.intersection(centers) for x in e}
        print("Prism:", k, len(ints), len(sums), len(aps))
    return ints


def transfer():
    # Boundaries select at least one entry in each of two triples.
    masks = [s for s in range(64) if s&7 and s&56]
    assert len(masks)==49
    index = {s:i for i,s in enumerate(masks)}
    W = [[None]*49 for _ in masks]
    valid = 0
    for subset in range(1<<17):
        C = {i for i in range(17) if (subset>>i)&1}
        if any(C.isdisjoint(e) for e in AP):
            continue
        valid += 1
        i,j = [index[sum(1<<h for h,x in enumerate(V) if x in C)] for V in (I,O)]
        cost = len(C.difference(I))
        if W[i][j] is None or W[i][j]>cost:
            W[i][j] = cost
    assert valid==33824
    def step(A):
        return [[min((x+y for x,y in zip(row,col)
                      if x is not None and y is not None), default=None)
                 for col in zip(*W)] for row in A]
    def end(A):
        return min(v+s.bit_count()+1+int(not (s&36 or t&9))
                   for s,row in zip(masks,A) for t,v in zip(masks,row) if v is not None)
    A = W
    values = []
    for k in range(2,12):
        A = step(A)
        values.append(end(A))
        assert values[-1]==4*k+3+(k+2)//6
        if k==5:
            fifth = A
    assert A==[[None if v is None else v+25 for v in row] for row in fifth]
    print("Tile covers and prism minima:", valid, values)


if __name__=='__main__':
    arithmetic_exclusion()
    local_pair()
    window()
    for k in (2,3,9,20):
        family(k)
    transfer()
