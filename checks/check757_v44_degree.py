"""Draft 44. Independent sets in the degree-four vertices on 56 points."""
from functools import cache
from itertools import combinations, combinations_with_replacement as multiset
from check757_v42_forty import g, parts


# A connected component is recorded as n,d,E. The other parameters follow.
ZERO = {(3, 2), (10, 3), (17, 4), (14, 2), (25, 2), (36, 2), (50, 4)}


def tau(v):
    n, d, e = v
    q, r = divmod(5*n - 2*d - e, 11)
    assert r == 0
    return q


def check_parameters():
    possible = set()
    for n in range(3, 57):
        for d in range(2, n):
            for t in range(1, n):
                w, z = 11*n-5*d+1-24*t, 7*n-4*d+2-15*t
                if min(w, z, 3*w-z) < 0 or not 2*(d-2) <= g(n, n-d, t) <= 31:
                    continue
                e = 5*n-2*d-11*t
                assert e >= 0
                if e == 0:
                    assert n == 7*d-11+11*w and g(n, n-d, t) == 2*(d-2)+4*w
                    if n <= 50 and w >= 3:
                        assert (n, w) in {(36, 3), (43, 3), (47, 4), (50, 3)}
                if e == 1:
                    assert n >= 8 and n != 49
                possible.add((n, d, e))
    assert all((n, d, 0) in possible for n, d in ZERO)
    assert g(56, 54, 25) == 31 and g(39, 31, 16) == 45
    assert {tuple(r[0] for r in p) for p in parts(39, 30, 16)
            if len(p) <= 2} == {(3, 36), (10, 29), (17, 22)}
    assert all(8*w-3*z+7-d < 14 for w, z, d in [(3, 6, 2), (3, 6, 4), (2, 1, 7)])
    assert [(h, a) for h in range(5, 57) for a in range(6)
            if 10-2*a >= 5*h+2*a-17] == [(5, 0)]
    print('Potential, component, and degree budgets PASS')


def permitted(v):
    n, d, e = v
    return (d >= 2 and ((e == 0 and (n, d) in ZERO)
                        or (e == 1 and n >= 8 and (5*n-2*d-e) % 11 == 0)))


def blocks(k):
    for profile in parts(56-k, 54-4*k, 25-k):
        x = tuple((n, n-m, 3*n+2*m-11*t) for n, m, t, w, z in profile)
        if all(map(permitted, x)):
            yield x


def join(vs):
    return sum(v[0] for v in vs)+1, sum(v[1] for v in vs)-3, sum(v[2] for v in vs)


def full(v):
    return v[2] == 0 and v[0] not in (3, 10)


@cache
def kind(x, p):
    # x is the block tuple, p is the multiset of four unordered block pairs.
    indices = sorted(set(sum(p, ())))
    if len(indices) > 3:
        return ''
    if not permitted(join([x[i] for i in indices])):
        return ''
    def count(i):
        return sum(i in e for e in p)
    def loops(i):
        return p.count((i, i))
    for i in indices:
        n, d, _ = x[i]
        if count(i) < 2 or loops(i) >= d or (n == 3 and loops(i)):
            return ''
        if sum(e.count(i) for e in p) > n:
            return ''
    if len(indices) == 1:
        return 'S'
    if len(indices) == 2:
        i, j = sorted(indices, key=loops, reverse=True)
        a, b = x[i], x[j]
        if (loops(i), loops(j)) == (2, 0) and not full(b) and a[0] not in (10, 17):
            return 'A'
        if (loops(i), loops(j)) == (1, 0):
            if b[0] == 3 and a[0] != 17:
                return 'B'
            if b[0] == 10 and a[0] == 8:
                return 'D'
        if (loops(i), loops(j)) == (2, 1) and b[0] == 8:
            return 'D'
        return ''
    if any(loops(i) for i in indices):
        for i in indices:
            if loops(i) and x[i][0] == 8 and count(i) == 2:
                if all(x[j][0] in (3, 10) for j in indices if j != i):
                    return 'E'
        return ''
    i, j, h = sorted(indices, key=count, reverse=True)
    if (count(i), count(j), count(h)) == (3, 3, 2):
        if x[i][0] == x[j][0] == 3 and not full(x[h]):
            return 'C'
    return ''


def project(x, rows, v):
    used = set(sum(rows[v], ()))
    y = [join([x[i] for i in used])]
    labels = dict.fromkeys(used, 0)
    for i, block in enumerate(x):
        if i not in used:
            labels[i] = len(y)
            y.append(block)

    def reindex(p):
        return tuple(sorted(tuple(sorted((labels[a], labels[b]))) for a, b in p))
    return tuple(y), tuple(reindex(p) for i, p in enumerate(rows) if i != v)


@cache
def all_orders(x, rows):
    if not rows:
        return len(x) == 1
    if not all(kind(x, p) for p in rows):
        return False
    return all(all_orders(*project(x, rows, i)) for i in range(len(rows)))


def conflict(x, p, q):
    if kind(x, p) != 'C' or kind(x, q) != 'C':
        return False
    common = set(sum(p, ())) & set(sum(q, ()))
    return len(common) >= 2 and any(x[i][0] == 10 or 23 <= x[i][0] <= 48 for i in common)


def options(x, prev):
    indices = range(len(x))
    for size in (1, 2, 3):
        for used in combinations(indices, size):
            merged = join([x[i] for i in used])
            remainder = [x[i] for i in indices if i not in used]
            if tuple(sorted([merged] + remainder)) not in prev:
                continue
            for p in multiset(multiset(used, 2), 4):
                if set(sum(p, ())) == set(used) and kind(x, p):
                    yield p


def surviving(x, k, prev):
    # Existence suffices for a necessary screen.
    opts = list(options(x, prev))
    required = set(range(len(x)))
    if set(sum((sum(p, ()) for p in opts), ())) != required:
        return False
    for rows in multiset(opts, k):
        if set(sum((sum(p, ()) for p in rows), ())) != required:
            continue
        if any(conflict(x, p, q) for p, q in combinations(rows, 2)):
            continue
        if any(sum(i in sum(p, ()) for p in rows) < 2
               for i, v in enumerate(x) if v[0] == 10):
            continue
        if all_orders(x, rows):
            return True
    return False


def degree_budget():
    # Supplement, sections 6 and 8. The on-paper arguments yield
    # limits for D+P, with the small components accounted separately.
    def bound(k, large, small):
        assert k == len(large)
        return k + sum(large)//2 + small
    for a in range(1,4):
        assert bound(3,[7]*a+[13]*(3-a),3 if a==3 else 0)==[19,16,16][a-1]
    for a in (2,3):
        assert bound(3,[6]*a+[13]*(3-a),a-1)==[16,14][a-2]
    assert bound(3,[7,7,13],0)==16
    assert bound(3,[7]*3,0)<=16
    assert bound(3,[7,10,10],1)==17
    assert bound(4,[7]*4,0)==18
    assert bound(4,[7,7,6,6],1)==18
    assert bound(4,[6,6,6,13],0)==19
    assert bound(2,[13,13],0)==15
    assert [bound(4,v,i) for v,i in [([4]*4,0),([4,4,6,6],1),
                       ([4,4,7,7],0),([4,4,4,13],0)]]==[12,15,15,16]
    # k=3. i,j,k count vertices with exactly the indicated two
    # neighbors in S, in the order xy, xz, yz. No triple contacts.
    assert 18-2-7-8==1
    configs=set()
    from itertools import product
    for style,px,py,pz in product('AB',range(3),range(6),range(6)):
        if style=='A' and px:continue
        for i,j,k in product(range(5),range(5),range(9)):
            dx,dy,dz=px+i+j,py+i+k,pz+j+k
            if dx>(4 if style=='A' else 2) or max(dy,dz)>8:continue
            n=3+px+py+pz+i+j+k
            assert 2*(n-3)==dx+dy+dz+px+py+pz
            if n>=18:
                assert n==18 and dy==dz==8 and py==pz==5
                configs.add((style,px,i,j,k))
    assert configs=={('A',0,2,2,1),('B',2,0,0,3)}
    assert 4*(2+5+5)+(8-5)>3*(18-2)
    print('Sections 6 and 8: degree budgets and equality exclusions PASS')


def main():
    degree_budget()
    check_parameters()
    expected = [
        {(55,), (3, 52)},
        {(54,), (3, 51), (10, 44), (3, 3, 48)},
        {(3, 50), (10, 43), (3, 3, 47), (3, 10, 40), (3, 3, 3, 44)},
        {(3, 3, 3, 43), (3, 3, 10, 36), (3, 3, 3, 3, 40)},
        {(3, 3, 3, 3, 3, 36)},
        set(),
    ]
    prev = {((56, 2, 1),)}
    for k, target in enumerate(expected, 1):
        prev = {x for x in blocks(k) if surviving(x, k, prev)}
        sizes = {tuple(a[0] for a in x) for x in prev}
        assert sizes == target, (k, sizes)
        for x in prev:
            if any(a[0] > 17 for a in x):
                assert x[-1][2] == 1
            for a in x:
                if a[0] in (36, 40, 43):
                    n, d, _ = a
                    assert (n, d, tau(a)) in ((36, 7, 15), (40, 6, 17), (43, 8, 18))
        print('k =', k, sorted(sizes))
    print('Four-pair restoration screens PASS')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    main()
