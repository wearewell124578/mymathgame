"""Erdős #757 第四十一稿。用纯整数核验无三圈且四圈附近圈数受限的局部交换证书。
Python 3.9+，仅用标准库。无需 LP 求解器，无外部数据依赖。
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product

M = 1_000_000
BONUS = 98_000
LIMIT = 444_289
X = 18_786

# 三个标号升序，追加本点的标号。
EDGE = {
    "0033": 148095, "0055": 148095, "0230": -9590, "0233": 128915,
    "0250": -13368, "0255": 121360, "0333": 74048, "0350": -74048,
    "0555": 20873, "2233": 119325, "2255": 72366, "2333": 47730,
    "2352": -24588, "2355": 21793, "2555": 20873, "3555": 20873,
}

# 根选择位，排好序的对子串，冲突边数标志。交换位置改标为 6。
MOVE = {
    "00103360": 2833, "00123360": 6888, "00133360": 3061,
    "001360": -4801, "00136550": -2087, "10000360": -7157,
    "10003060": 13176, "10003260": 22830, "100060": -26770,
    "10006230": 19515, "10006550": -10437, "10022260": 7485,
    "10022262": -23186, "10022360": 5218, "10023260": 28527,
    "10023261": 24472, "100260": -26770, "10026550": -10437,
    "10202262": -7305, "10202361": 5218, "10206222": -2856,
    "10222362": -1679,
}


def digits(word):
    return ''.join(map(str, word))


def edge_transfer(row):
    key = digits(sorted(row))
    p = [EDGE.get(key + str(s), 0) for s in row]
    return 3*p[0] - sum(p)


def pairs(a):
    return tuple((a[i], a[i+1]) for i in range(0, len(a), 2))


def viable(b, a, edges):
    """必要条件。b 是根选择位，a 是各个子点在根边上的标号。"""
    vacant = [j for j, e in enumerate(pairs(a)) if not any(x % 2 for x in e)]
    if b:
        if not vacant or 1 in a:
            return False
    else:
        if vacant or a.count(1) > 1:
            return False
        return all(x != 1 or a[i ^ 1] == 0 for i, x in enumerate(a))

    # 每条根的私边各选一个能交换的子点，必有一条冲突约束。
    choices = [[i for i in (2*j, 2*j+1) if a[i] == 2] for j in vacant]
    return all(any(e.issubset(choice) for e in edges) for choice in product(*choices))


@lru_cache(None)
def conflict_families(donors):
    """枚举二元、三元冲突约束，顶点为带可换点的子点下标。"""
    candidates = []
    for k in (2, 3):
        for g in combinations(donors, k):
            if len({i//2 for i in g}) == k:
                candidates.append(frozenset(g))

    def extend(start, family):
        yield family
        for n in range(start, len(candidates)):
            new = candidates[n]
            if any(len(f & new) > 1 for f in family):
                continue
            if any(sum(i in f for f in family) >= 2 for i in new):
                continue
            # 度至多二的线性系统有三圈当且仅当三条边两两相交。
            # 无三圈时，四圈在边相交图中是一个诱导四圈。
            bad = False
            for f, g in combinations(family, 2):
                if new & f and new & g and f & g:
                    bad = True
                    break
            if bad:
                continue
            for three in combinations(family, 3):
                four = three + (new,)
                if all(sum(bool(e & f) for f in four if e != f) == 2 for e in four):
                    bad = True
                    break
            if not bad:
                yield from extend(n + 1, family + (new,))
    return tuple(extend(0, ()))


def root_group(b, a):
    """根可换时，一种根选中和两种子点选中构成三元组。"""
    yield b, a
    empty = [i for i in range(0, len(a), 2) if a[i] % 2 + a[i+1] % 2 == 0]
    if b and len(empty) == 1:
        j = empty[0]
        assert a[j:j+2] == (0, 0)
        for i in (j, j+1):
            yield 0, a[:i] + (1,) + a[i+1:]


def after_swap(a, edges, i):
    """把下标 i 的可换点换回子点 i。"""
    assert a[i] == 2
    adj = {j for e in edges if i in e and len(e) == 2 for j in e if j != i}
    out = list(a)
    out[i] = 3
    for j in adj:
        out[j] = 0
    reduced = tuple(e - {i} for e in edges if not e & adj and len(e - {i}) >= 2)
    return tuple(out), reduced


def move_price(b, a, edges, i):
    assert a[i] == 3
    marked = a[:i] + (6,) + a[i+1:]
    key = ''.join(sorted(digits(sorted(p)) for p in pairs(marked)))
    g = min(2, sum(len(e) == 2 for e in edges)) if b else 0
    return MOVE.get(str(b) + key + str(g), 0)


def global_term(b, a, edges):
    """返回 2T+J+2K-2Q-H。"""
    pair_list = pairs(a)
    empty = [j for j, e in enumerate(pair_list) if not any(x % 2 for x in e)]
    labels = tuple(tuple(sorted(e)) for e in pair_list)
    source = int(b and len(empty) == 1 and labels.count((0, 3)) + labels.count((2, 3)) == 2)
    hard = int(source and (0, 3) in labels)
    twins = double = 0
    for i in range(len(a)):
        for j in range(len(pair_list)):
            if i//2 == j:
                continue
            if {i, 2*j} in edges and {i, 2*j+1} in edges:
                twins += 1
                if b and len(empty) == 2 and i//2 in empty and j in empty:
                    double += 1
    critical = 0
    if b and a == (2,)*6:
        for e in edges:
            if len(e) != 2:
                continue
            i, j = sorted(e)
            if {i, j^1} not in edges or {i^1, j} not in edges:
                continue
            other = [s for s in range(6) if s//2 not in (i//2, j//2)]
            if all(sum(f <= {i, j, s} for f in edges) == 1 for s in other):
                critical = 1
    return 2*twins + double + 2*critical - 2*source - hard


def score(b, a, edges):
    """返回三倍整数费用。另核对每次交换的目标满足必要条件。"""
    assert viable(b, a, edges)
    raw = M*b - X*global_term(b, a, edges)
    arms = pairs(a)
    contribution = [int((not (x % 2 or y % 2)) if b else (1 in (x, y))) for x, y in arms]
    for e, k in zip(arms, contribution):
        own = 2*(sum(contribution)-k) + b
        raw -= edge_transfer((own,) + e)
    for i, x in enumerate(a):
        if not (b or a[i^1] % 2):
            continue
        if x == 3:
            raw -= 2*move_price(b, a, edges, i)
        elif x == 2:
            changed, reduced = after_swap(a, edges, i)
            assert viable(b, changed, reduced)
            raw += move_price(b, changed, reduced, i)
    return 3*raw + BONUS*(3-len(arms))


# 第二部分为含四圈的球。沿用第四十稿普通臂简化，只保留条件与费用核验。
def child_sets(sizes):
    """逐行填写特殊边中的子点。第 i 对子点的编号为 2i,2i+1。"""
    def rows(done, taken, pairs):
        if len(done) == len(sizes):
            yield done, pairs
            return

        def extend(row, used):
            if len(row) == sizes[len(done)]:
                if done and len(done[-1]) == len(row) and done[-1] > row:
                    return
                yield from rows(done + (row,), taken + row, used)
                return
            choices = [i for i in range(2 * used) if taken.count(i) < 2]
            if used < 3:
                choices.append(2 * used)
            for i in choices:
                if row and row[-1] // 2 >= i // 2:
                    continue  # 不能与同一根边共两个点
                yield from extend(row + (i,), max(used, i // 2 + 1))
        yield from extend((), pairs)
    yield from rows((), (), 0)


def fill_leaves(children, budget):
    """每复用一个已编号的叶点，独立圈数加一。叶点编号从 6 开始。"""
    def rec(arms, used, stop, left):
        if len(arms) == len(children):
            yield arms, stop, left
            return
        row = children[len(arms)]
        need = 3 - len(row)
        avail = [i for i in range(6, stop) if used.count(i) < 3]
        for count in range(min(need, left) + 1):
            for old in combinations(avail, count):
                new_stop = stop + need - count
                leaves = old + tuple(range(stop, new_stop))
                edge = row + leaves
                if all(len(set(edge).intersection(e)) <= 1 for e in arms):
                    yield from rec(arms + (edge,), used + leaves, new_stop, left - count)
    yield from rec((), (), 6, budget)


def add_boundary(arms, stop, budget):
    """添加边界的二元、三元约束，每个 s 元约束耗费 s-1。"""
    def rec(boundary, left):
        edges = arms + boundary
        if not left:
            mult = Counter(i for e in edges for i in e if i >= 6)
            # 每条留下的特殊边须有至少两个子点，或者碰到共用叶点。
            if all(sum(i < 6 for i in e) >= 2 or any(mult[i] >= 2 for i in e)
                   for e in arms):
                yield boundary
            return
        avail = [i for i in range(6, stop) if sum(i in e for e in edges) < 3]
        for size in range(2, min(3, left + 1) + 1):
            for edge in combinations(avail, size):
                if boundary and edge <= boundary[-1]:
                    continue
                if all(len(set(edge).intersection(e)) <= 1 for e in edges):
                    yield from rec(boundary + (edge,), left - size + 1)
    yield from rec((), budget)


def code(arms, boundary):
    """保留边的两类，再按重排后的关联行给出同构码。"""
    sizes = [sum(i < 6 for i in e) for e in arms]
    groups = [permutations([j for j, u in enumerate(sizes) if u == s])
              for s in (3, 2, 1)]
    best = None
    for a, b, c, y in product(*groups, permutations(boundary)):
        edges = tuple(arms[i] for i in a + b + c) + y

        def incident(i):
            return tuple(j for j, e in enumerate(edges) if i in e)

        pairs = sorted(tuple(sorted((incident(i), incident(i + 1))))
                       for i in (0, 2, 4))
        leaves = sorted(incident(i) for i in set(x for e in arms for x in e if x >= 6))
        z = (len(arms), tuple(pairs), tuple(leaves))
        if best is None or z < best:
            best = z
    return best


def shapes(rank):
    if not rank:
        yield 0, (), (), 6
        return
    seen = set()
    for length in range(1, 2 * rank + 1):
        for sizes in combinations_with_replacement((3, 2, 1), length):
            budget = rank - sum(s - 1 for s in sizes)
            if sizes.count(1) > 2 * budget:
                continue
            for children, pairs in child_sets(sizes):
                for arms, stop, left in fill_leaves(children, budget):
                    for boundary in add_boundary(arms, stop, left):
                        key = code(arms, boundary)
                        if key not in seen:
                            seen.add(key)
                            yield pairs, arms, boundary, stop


def conditions(pairs, arms, boundary, stop):
    """枚举强制叶点以及各子点的有效普通臂数。"""
    can_force = [i for i in range(6, stop) if not any(i in e for e in boundary)
                 and sum(i in e for e in arms) < 3]
    choices = [range(3 - sum(i in e for e in arms)) for i in range(2 * pairs)]
    extra = list(combinations_with_replacement(range(3), 2))
    for flags in product((0, 1), repeat=len(can_force)):
        fixed = tuple(i for i, f in zip(can_force, flags) if f)
        for first in product(*choices):
            for d in range(pairs, 4):
                for more in combinations_with_replacement(extra, d - pairs):
                    yield fixed, first + sum(more, ())


@lru_cache(128)
def leaf_table(arms, boundary, stop, fixed):
    """对子点的每个状态，列最省的特殊叶点选择和简化后的私边信息。"""
    free = tuple(i for i in range(6, stop) if i not in fixed)
    used = sorted(set(i for e in arms for i in e if i < 6))
    out = {}
    for bits in product((0, 1), repeat=len(used)):
        chosen = {i for i, b in zip(used, bits) if b}
        mask = sum(1 << i for i in chosen)
        least = 100
        ways = Counter()
        for more in product((0, 1), repeat=len(free)):
            count = sum(more)
            if count > least:
                continue
            pool = chosen | set(fixed) | {i for i, b in zip(free, more) if b}
            solo = []
            private = Counter(fixed)
            for edge in arms + boundary:
                hit = pool.intersection(edge)
                if not hit:
                    break
                if len(hit) == 1:
                    x = hit.pop()
                    solo.append((x, edge))
                    private[x] += 1
            else:
                if count < least:
                    least = count
                    ways.clear()
                # 子点是否只有一条私边还需计入根边及普通臂，暂保留全部记录。
                # 叶点的私边数已经可知，仅在它恰有一条私边时才会影响子点。
                info = tuple((x, tuple(i for i in e if i < 6 and i != x))
                             for x, e in solo if x < 6 or private[x] == 1)
                ways[info] += 1
        if ways:
            out[mask] = (least, tuple(ways.items()))
    used_mask = sum(1 << i for i in used)
    return tuple(out.get(i & used_mask) for i in range(64))


@lru_cache(None)
def child_table(base):
    """子点状态，掩码，根选择，普通叶点代价，除特殊叶点外的总代价。"""
    out = []
    for bits in product((0, 1), repeat=len(base)):
        root = int(any(not bits[i] and not bits[i + 1] for i in range(0, len(base), 2)))
        count = sum((1 - a) * k for a, k in zip(bits, base))
        mask = sum(a << i for i, a in enumerate(bits))
        out.append((bits, mask, root, count, sum(bits) + root + count))
    return out


def triangle_free(pair_count, arms, boundary):
    central = tuple((-1, 2*i, 2*i+1) for i in range(pair_count))
    for triple in combinations(central + arms + boundary, 3):
        a, b, c = map(set, triple)
        if a & b and b & c and c & a and not a & b & c:
            return False
    return True


def square_value(bits, root, base, info):
    k = list(base)
    for x, others in info:
        if x < 6:
            k[x] += 1
    for x, others in info:
        # 当 x 为选中子点时，根边私有性须另计。
        if x >= 6 or k[x] + int(not root and not bits[x ^ 1]) == 1:
            for i in others:
                k[i] += 1
    assert all(0 <= q <= 2 for q in k)
    word = tuple(2*q+b for q, b in zip(k, bits))
    row_list = pairs(word)
    own = [int((not (x % 2 or y % 2)) if root else (1 in (x, y))) for x, y in row_list]
    total = M*root
    for e, t in zip(row_list, own):
        total -= edge_transfer((2*(sum(own)-t)+root,) + e)
    # 这一类根只计来源 Q,H，无根交换和冲突图支出。
    if root and sum(own) == 1:
        labels = [tuple(sorted(e)) for e in row_list]
        if labels.count((0, 3)) + labels.count((2, 3)) == 2:
            total += X*(2 + int((0, 3) in labels))
    return total


def check_case(arms, boundary, stop, fixed, base):
    d = len(base) // 2
    table = leaf_table(arms, boundary, stop, fixed)
    winners = []
    opt = 100
    for bits, mask, root, count, cost in child_table(base):
        if cost > opt or table[mask] is None:
            continue
        extra, options = table[mask]
        value = cost + extra
        if value > opt:
            continue
        if value < opt:
            opt = value
            winners.clear()
        winners.append((bits, root, count, options))
    mass = amount = 0
    for bits, root, count, options in winners:
        for info, num in options:
            weight = num << count
            mass += weight
            amount += weight * square_value(bits, root, base, info)
    numerator = 3 * amount + BONUS * (3 - d) * mass
    assert mass and numerator <= LIMIT * 3 * mass, (arms, boundary, fixed, base)
    return numerator, 3 * mass


def check_squares():
    for rank in range(3):
        count = forms = 0
        peak = Fraction(-10**9)
        for m, arms, boundary, stop in shapes(rank):
            if not triangle_free(m, arms, boundary):
                continue
            forms += 1
            for fixed, base in conditions(m, arms, boundary, stop):
                count += 1
                num, den = check_case(arms, boundary, stop, fixed, base)
                peak = max(peak, Fraction(num, den))
        assert (forms, count, peak) == ((1, 84, 444288), (3, 3472, 444288), (44, 99028, 444288))[rank]
        print("R=%d: %d shapes, %d cases, maximum %s" % (rank, forms, count, peak), flush=True)


def example():
    """正文的二十二点整数例，直接查四点条件、等差边、短圈及球秩。"""
    v = 2
    x = [2*20**(i+1) for i in range(3)]
    y = [2*t-v for t in x]
    edges = [(v, x[i], y[i]) for i in range(3)]
    for i in range(3):
        a, b = 2*20**(4+i), 2*20**(7+i)
        for p, q in ((x[i], a), (a, b), (b, y[(i+1) % 3])):
            edges.append((p, (p+q)//2, q))
    points = sorted({p for e in edges for p in e})
    assert len(points) == 22
    assert all(len({b-a for a, b in combinations(t, 2)}) >= 5 for t in combinations(points, 4))
    ap = {e for e in combinations(points, 3) if e[0]+e[2] == 2*e[1]}
    assert ap == {tuple(sorted(e)) for e in edges}
    graph = {node: set() for node in points + edges}
    for e in edges:
        for u in e:
            graph[u].add(e)
            graph[e].add(u)
    assert max(map(len, graph.values())) == 3

    def search(src, omit):
        dist = {src: 0}
        queue = [src]
        for u in queue:
            for w in graph[u]:
                if w not in dist and {u, w} != omit:
                    dist[w] = dist[u] + 1
                    queue.append(w)
        return dist

    assert min(search(u, {u, e}).get(e, 99)+1 for e in edges for u in e) == 10
    ball = {u for u, d in search(v, set()).items() if d <= 5}
    assert sum(len(graph[u] & ball) for u in ball)//2 - len(ball)+1 == 3


def main():
    if not __debug__:
        raise RuntimeError("Please run without -O or -OO")
    for row in product(range(6), repeat=3):
        assert sum(edge_transfer(row[i:] + row[:i]) for i in range(3)) == 0
    possible = tuple(combinations_with_replacement((0, 2, 3, 5), 2))
    for d in range(4):
        tested = 0
        peak = Fraction(-10**9)
        for arms in combinations_with_replacement(possible, d):
            a = sum(arms, ())
            b = int(any(not (x % 2 or y % 2) for x, y in arms))
            donors = tuple(i for i, x in enumerate(a) if x == 2)
            for edges in conflict_families(donors):
                if not viable(b, a, edges):
                    continue
                costs = [score(r, word, edges) for r, word in root_group(b, a)]
                total, weight = sum(costs), 3*len(costs)
                assert total <= LIMIT*weight, (b, a, edges, total, weight)
                tested += 1
                peak = max(peak, Fraction(total, weight))
        assert (tested, peak) == ((1, 98000), (8, Fraction(1196000, 3)),
                                  (43, Fraction(1332860, 3)), (375, 444289))[d]
        print("d=%d: %d groups, maximum %s" % (d, tested, peak), flush=True)
    check_squares()
    example()
    assert 9*(M-LIMIT) > 5*M
    assert M-LIMIT < 6*BONUS
    print("All exact checks passed.")


if __name__ == '__main__':
    main()
