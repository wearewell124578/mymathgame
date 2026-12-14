"""第四十稿　最小覆盖的局部重抽样。Python 3.9+，仅用标准库。
直接运行，遍历全部条件，验证每个根的整数不等式。
不要求安装线性规划软件，也不读取任何数据文件。
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product

SCALE = 1_000_000
BONUS = 80_000
LIMIT = 443_942

# 键为三枚标号升序排列。值为 P, A, B 各自在三枚标号上的数值，缺省行全零。
PRICE = {
    "001": ((0, 0, 0), (0, 0, 0), (3, 3, 3)),
    "003": ((0, 0, 147980), (0, 0, 0), (0, 0, 0)),
    "005": ((0, 0, 147980), (0, 0, 0), (0, 0, 0)),
    "012": ((0, 36174, 0), (0, 0, -35041), (5938, 313, 313)),
    "023": ((-11803, 0, 104467), (-901, 6070, 0), (874, 381, 381)),
    "025": ((-26141, 0, 38072), (0, 0, 20377), (10304, 10304, 13832)),
    "033": ((0, 71697, 71697), (0, 24388, 24388), (0, 0, 0)),
    "034": ((-78428, 32028, 0), (22570, -5389, 0), (0, -38799, 48349)),
    "035": ((-44834, 0, 135844), (973, 0, -43991), (-11178, -8214, -8214)),
    "055": ((0, 51461, 51461), (0, 0, 0), (11265, 0, 0)),
    "223": ((0, 0, 90916), (0, 0, -13463), (-6127, -6127, 5865)),
    "225": ((0, 0, 0), (3511, 3511, 0), (-7486, -7486, -7486)),
    "233": ((0, 0, 0), (0, -1883, -1883), (17672, 0, 0)),
    "234": ((0, 26773, -27838), (0, 0, 0), (0, 0, 19914)),
    "235": ((0, 0, 98341), (0, 9837, 0), (-1719, 7186, -4955)),
    "245": ((-2782, 17863, 0), (0, 0, 0), (-20090, -25961, -20090)),
    "255": ((0, 18701, 18701), (0, 7642, 7642), (7011, 5022, 5022)),
    "335": ((0, 0, 0), (0, 0, 0), (39011, 39011, 39011)),
    "345": ((0, 0, 24750), (0, 0, 0), (0, 0, 0)),
    "355": ((0, 20375, 20375), (0, 0, 0), (0, -27338, -27338)),
    "555": ((0, 0, 0), (0, 0, 0), (-14970, -14970, -14970)),
}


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


@lru_cache(None)
def triangles(arms, d):
    """每条根边的每个三圈。0 表示根为第三点，1 或 2 表示另一交点的位置。"""
    out = []
    for j in range(d):
        roles = []
        for x in (2 * j, 2 * j + 1):
            for e in arms:
                if x not in e:
                    continue
                for y in e:
                    if y != x and y < 6:
                        roles.append(1 + x % 2)
                if x % 2 == 0:
                    for f in arms:
                        if x + 1 in f and set(e).intersection(f):
                            roles.append(0)
        out.append(tuple(roles))
    return tuple(out)


@lru_cache(None)
def transfer(row, roles):
    key = ''.join(str(x) for x in sorted(row))
    if key not in PRICE:
        return 0
    ind = [key.index(str(x)) for x in row]
    p, a, b = PRICE[key]
    amount = 3 * p[ind[0]] - sum(p[i] for i in ind)
    for role in roles:
        if role == 0:
            amount -= 2 * b[ind[0]]
        else:
            amount += a[ind[0]] - a[ind[role]] + b[ind[3 - role]]
    return amount


def score(bits, root, base, info, cycles):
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
    own = []
    for i in range(0, len(bits), 2):
        hits = bits[i] + bits[i + 1]
        if root:
            own.append(int(hits == 0))
        else:
            own.append(int(hits == 1 and bits[i] * k[i] + bits[i+1] * k[i+1] == 0))
    total = SCALE * root
    for j, roles in enumerate(cycles):
        i = 2 * j
        row = (2 * (sum(own) - own[j]) + root, 2 * k[i] + bits[i],
               2 * k[i + 1] + bits[i + 1])
        total -= transfer(row, roles)
    return total


def check_case(arms, boundary, stop, fixed, base):
    d = len(base) // 2
    table = leaf_table(arms, boundary, stop, fixed)
    cycles = triangles(arms, d)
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
            amount += weight * score(bits, root, base, info, cycles)
    numerator = 3 * amount + BONUS * (3 - d) * mass
    assert mass and numerator <= LIMIT * 3 * mass, (arms, boundary, fixed, base)
    return numerator, 3 * mass


def verify_prices():
    for key, rows in PRICE.items():
        assert key == ''.join(sorted(key)) and len(key) == 3
        assert all(len(r) == 3 for r in rows)
        assert all(v == row[key.index(s)] for row in rows for s, v in zip(key, row))
    # 顺带检查每个标号组合和每种第三点位置的守恒。
    for row in product(range(6), repeat=3):
        for third in range(-1, 3):
            total = 0
            for i in range(3):
                roles = ()
                if third != -1:
                    roles = (0 if i == third else 3 - ((third-i) % 3),)
                total += transfer(row[i:] + row[:i], roles)
            assert total == 0


def check_sample(pairs, arms, boundary, stop, index):
    """每种形状抽一例，展开普通臂后直接穷举覆盖，另算标号和三圈。"""
    d = max(pairs, 2)
    allowed = [i for i in range(6, stop) if all(i not in e for e in boundary)
               and sum(i in e for e in arms) < 3]
    fixed = tuple(allowed[index % 2::2])
    base = [0] * (2 * d)
    extra = ()
    for i in range(2 * d):
        if sum(i in e for e in arms) < 2:
            base[i] = 1
            extra = ((i, stop, stop + 1),)
            break
    expected = check_case(arms, boundary, stop, fixed, tuple(base))
    center = tuple((-1, i, i + 1) for i in range(0, 2*d, 2))
    edges = center + arms + boundary + extra + tuple((i,) for i in fixed)
    free = sorted(set(x for e in edges for x in e) - set(fixed))
    weight = amount = 0
    for size in range(len(free) + 1):
        for chosen in combinations(free, size):
            selected = set(fixed).union(chosen)
            hit = [selected.intersection(e) for e in edges]
            if not all(hit):
                continue
            private = Counter(next(iter(s)) for s in hit if len(s) == 1)
            weight += 1
            amount += SCALE * int(-1 in selected)
            for j, row in enumerate(center):
                labels = []
                for x in row:
                    k = 0
                    for i, e in enumerate(edges):
                        if i == j or x not in e or len(hit[i]) != 1:
                            continue
                        y = next(iter(hit[i]))
                        if x == y or (x not in selected and private[y] == 1):
                            k += 1
                    labels.append(2*k + int(x in selected))
                # 三圈的检测仅使用根边与三元内部边。
                key = ''.join(str(v) for v in sorted(labels))
                if key not in PRICE:
                    continue
                p, a, b = PRICE[key]
                pos = [key.index(str(v)) for v in labels]
                amount -= 3*p[pos[0]] - sum(p[i] for i in pos)
                rest = [e for e in center + arms + extra if e != row]
                for f, g in combinations(rest, 2):
                    xy = set(row).intersection(f), set(row).intersection(g)
                    if not all(xy) or not set(f).intersection(g) or xy[0] == xy[1]:
                        continue
                    third = next(i for i, x in enumerate(row) if all(x not in s for s in xy))
                    if third == 0:
                        amount += 2*b[pos[0]]
                    else:
                        amount -= a[pos[0]] - a[pos[3-third]] + b[pos[third]]
        if weight:
            break
    assert expected == (3*amount + BONUS*(3-d)*weight, 3*weight)


def arithmetic_example():
    points = (1, 2, 7, 13, 22, 24, 31, 38, 41)
    for four in combinations(points, 4):
        assert len({b-a for a, b in combinations(four, 2)}) >= 5
    assert [e for e in combinations(points, 3) if e[0] + e[2] == 2*e[1]] == [
        (1, 7, 13), (2, 13, 24), (7, 24, 41), (13, 22, 31), (24, 31, 38)]


def main():
    if not __debug__:
        raise RuntimeError("Please run without -O or -OO")
    verify_prices()
    arithmetic_example()
    for rank, expected in enumerate(((1, 84, 443940), (6, 5208, 443940), (109, 191236, 443942))):
        forms = cases = 0
        hi, den = -1, 1
        for pairs, arms, boundary, stop in shapes(rank):
            forms += 1
            check_sample(pairs, arms, boundary, stop, forms)
            for fixed, base in conditions(pairs, arms, boundary, stop):
                cases += 1
                num, div = check_case(arms, boundary, stop, fixed, base)
                if num * den > hi * div:
                    hi, den = num, div
        result = forms, cases, Fraction(hi, den)
        print("rank %d: %d shapes, %d cases, maximum %s" % ((rank,) + result), flush=True)
        assert result == expected
    assert 9 * (SCALE - LIMIT) > 5 * SCALE
    assert SCALE - LIMIT < 7 * BONUS
    print("All exact inequalities passed.")


if __name__ == '__main__':
    main()
