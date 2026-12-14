"""Independently verify the finite check in Section 5. Python 3.10+, standard library.

Run `python recheck757.py` for the independent check, or run
`python recheck757.py --reference check757.py` to compare both implementations.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path


ARMS = ((1, 2), (3, 4), (5, 6))
STAR = tuple((0, *arm) for arm in ARMS)
ARM_PAIRS = {frozenset(arm) for arm in ARMS}
CHOICES = tuple(tuple(leaf) for leaf in product(*ARMS))


def edge_order(edge):
    return -len(edge), edge


def trace_representatives():
    maps = [
        (0, *image)
        for image in permutations(range(1, 7))
        if {frozenset((image[j], image[j + 1])) for j in (0, 2, 4)} == ARM_PAIRS
    ]
    assert len(maps) == 48
    neighbors = set(range(1, 7))
    options = [
        edge
        for size in (2, 3)
        for edge in combinations(sorted(neighbors), size)
        if all(not arm <= set(edge) for arm in ARM_PAIRS)
    ]
    representatives = set()
    count = 0
    # Twelve incidences allow at most six traces of size two or three.
    for size in range(7):
        for chosen in combinations(options, size):
            degrees = Counter(v for edge in chosen for v in edge)
            if any(degree > 2 for degree in degrees.values()):
                continue
            pairs = [pair for edge in chosen for pair in combinations(edge, 2)]
            pair_set = set(pairs)
            if len(pair_set) != len(pairs):
                continue
            if any(not any(p in pair_set for p in combinations(t, 2)) for t in CHOICES):
                continue
            if any(len(e) == 3 and tuple(sorted(neighbors - set(e))) in chosen for e in chosen):
                continue
            count += 1
            full = chosen + tuple((v,) for v in sorted(neighbors) for _ in range(2 - degrees[v]))
            normal = min(
                tuple(sorted(tuple(sorted(g[v] for v in edge)) for edge in full))
                for g in maps
            )
            representatives.add(tuple(sorted(normal, key=edge_order)))
    return count, representatives


def completions(trace):
    edges = [list(e) for e in STAR + trace]
    slots = [j for j in range(3, len(edges)) for _ in range(3 - len(edges[j]))]
    pairs = {pair for edge in edges for pair in combinations(edge, 2)}
    outside_degrees = []

    def fill(position):
        if position == len(slots):
            yield tuple(tuple(edge) for edge in edges)
            return
        edge = edges[slots[position]]
        end = len(outside_degrees)
        # Assign one incidence at a time to an existing point or the next point.
        for j in range(max(0, edge[-1] - 6), end + 1):
            is_new = j == end
            if not is_new and outside_degrees[j] == 3:
                continue
            v = j + 7
            additions = {(w, v) for w in edge}
            if pairs & additions:
                continue
            pairs.update(additions)
            edge.append(v)
            if is_new:
                outside_degrees.append(1)
            else:
                outside_degrees[j] += 1
            yield from fill(position + 1)
            if is_new:
                outside_degrees.pop()
            else:
                outside_degrees[j] -= 1
            edge.pop()
            pairs.difference_update(additions)

    yield from fill(0)


def incident(E):
    stars = defaultdict(list)
    for edge in E:
        for v in edge:
            stars[v].append(edge)
    return stars


def passes_local(E):
    stars = incident(E)
    edge_set = {frozenset(e) for e in E}
    neighbors = {v: set().union(*map(set, es)) - {v} for v, es in stars.items()}
    saturated = {v for v in stars if len(stars[v]) == 3}
    for v in saturated:
        for leaves in product(*(set(e) - {v} for e in stars[v])):
            leaf_set = frozenset(leaves)
            if leaf_set in edge_set and frozenset(neighbors[v] - leaf_set) in edge_set:
                return False
            if all(y not in neighbors[x] and (x in saturated or y in saturated)
                   for x, y in combinations(leaves, 2)):
                return False
    return True


class View:
    def __init__(self, E, first, second):
        stars = incident(E)
        common = set().union(*map(set, stars[first])) & set().union(*map(set, stars[second]))
        self.edges = frozenset(frozenset(edge) for edge in E if common.intersection(edge))
        self.vertices = sorted(set().union(*self.edges))
        self.adj = {v: set().union(*(e for e in self.edges if v in e)) - {v}
                    for v in self.vertices}
        colors = {v: {first: 0, second: 1}.get(v, 2 if v in common else 3)
                  for v in self.vertices}
        history = []
        while True:
            tags = {v: (colors[v], tuple(sorted(colors[x] for x in self.adj[v])))
                    for v in self.vertices}
            hist = tuple(sorted(tags.values()))
            history.append(hist)
            numbering = {tag: i for i, tag in enumerate(sorted(set(hist)))}
            previous_count = len(set(colors.values()))
            colors = {v: numbering[tags[v]] for v in self.vertices}
            if len(numbering) == previous_count:
                break
        self.colors = colors
        self.classes = defaultdict(list)
        for v, c in colors.items():
            self.classes[c].append(v)
        self.key = (tuple(history), tuple(sorted(tuple(sorted(colors[x] for x in e))
                                                 for e in self.edges)))


def isomorphic(a, b):
    if a.edges == b.edges and a.colors == b.colors:
        return True
    order = sorted(a.vertices, key=lambda u: (len(a.classes[a.colors[u]]), -len(a.adj[u])))
    mapping = {}
    taken = set()
    completed_edges = defaultdict(list)
    positions = {v: i for i, v in enumerate(order)}
    for edge in a.edges:
        completed_edges[max(positions[v] for v in edge)].append(edge)

    def search(i):
        if i == len(order):
            return True
        u = order[i]
        for v in b.classes[a.colors[u]]:
            if v in taken or any((x in a.adj[u]) != (y in b.adj[v]) for x, y in mapping.items()):
                continue
            mapping[u] = v
            if all(frozenset(mapping[x] for x in e) in b.edges for e in completed_edges[i]):
                taken.add(v)
                if search(i + 1):
                    return True
                taken.remove(v)
            del mapping[u]
        return False

    return search(0)


@cache
def view(E, first, second):
    return View(E, first, second)


def trim_exact(pool):
    index = defaultdict(list)
    for E in pool:
        for neighbor in range(1, 7):
            supply = view(E, neighbor, 0)
            index[supply.key].append(supply)

    def supported(E, neighbor):
        demand = view(E, 0, neighbor)
        return any(isomorphic(demand, supply) for supply in index[demand.key])

    return [E for E in pool if all(supported(E, neighbor) for neighbor in range(1, 7))]


def partitions(points):
    if not points:
        yield ()
        return
    first, *tail = points
    for size in range(len(points)):
        for subset in combinations(tail, size):
            remaining = tuple(v for v in tail if v not in subset)
            for later in partitions(remaining):
                yield ((first, *subset), *later)


def cover_excludes(E):
    scale = 10**10
    a, b, w = 31 * scale // 10, 39 * scale // 10 - 1, 182 * scale // 100 + 1
    light_limit, double_limit, t = 49 * scale // 10 + 1, 8 * scale + 1, 15 * scale
    stars = incident(E)
    boundary = tuple(sorted(x for x in stars if len(stars[x]) < 3))
    edge_masks = {x: sum(1 << i for i, e in enumerate(E) if x in e) for x in stars}
    all_edges = (1 << len(E)) - 1

    @cache
    def cover(mask):
        if not mask:
            return 0
        edge = E[(mask & -mask).bit_length() - 1]
        return 1 + min(cover(mask & ~edge_masks[x]) for x in edge)

    cover_empty = t * cover(all_edges)
    cover_one = {x: t * cover(all_edges & ~edge_masks[x]) for x in boundary}
    cover_two = {(x, y): t * cover(all_edges & ~(edge_masks[x] | edge_masks[y]))
                 for x in boundary for y in boundary if x != y}
    base = a * (len(stars) - len(boundary)) + b * len(E)
    for blocks in partitions(boundary):
        base_bound = base + (1 - len(blocks)) * w
        if base_bound >= cover_empty:
            continue
        for heavy_flags in product((False, True), repeat=len(blocks)):
            bound = base_bound + sum(heavy_flags) * light_limit
            if bound >= cover_empty:
                continue
            light = [b for b, heavy in zip(blocks, heavy_flags) if not heavy]
            if any(bound >= cover_one[x] for block in light for x in block):
                continue
            if any(bound >= cover_two[x, y] for b, c in combinations(light, 2) for x in b for y in c):
                continue
            if bound + double_limit - light_limit >= cover_empty:
                if any(edge_masks[x] & edge_masks[y] and bound >= max(cover_one[x], cover_one[y])
                       for block, heavy in zip(blocks, heavy_flags) if heavy
                       for x, y in combinations(block, 2)):
                    continue
            return False
    return True


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, help="compare with this copy of check757.py")
    arguments = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Please run without -O")

    labeled_traces, traces = trace_representatives()
    print(f"labeled traces {labeled_traces}, root trace orbits {len(traces)}", flush=True)
    pool = [E for tr in sorted(traces) for E in completions(tr) if passes_local(E)]
    print(f"independent local candidates {len(pool)}", flush=True)

    if arguments.reference is not None:
        reference = run_path(str(arguments.reference))
        assert set(reference["traces"]()) == traces
        ref_pool = [E for tr in traces for E in reference["completions"](tr) if reference["possible"](E)]
        assert len(pool) == len(ref_pool) and set(pool) == set(ref_pool)
        print("candidate sets exactly equal", flush=True)

    for round_number in range(1, 5):
        if round_number == 3:
            if arguments.reference is not None:
                for E in ref_pool:
                    assert cover_excludes(E) == reference["excluded"](E)
                print(f"exact cover agrees on all {len(ref_pool)} reference inputs", flush=True)
                ref_pool = [E for E in ref_pool if not reference["excluded"](E)]
            pool = [E for E in pool if not cover_excludes(E)]
            print(f"after exact cover {len(pool)}", flush=True)

        pool = trim_exact(pool)
        if arguments.reference is not None:
            ref_pool = reference["trim"](ref_pool)
            assert len(pool) == len(ref_pool) and set(pool) == set(ref_pool)
        print(f"overlap {round_number}: exact {len(pool)}", flush=True)

    assert not pool
    print("independent PASS", flush=True)


if __name__ == "__main__":
    main()
