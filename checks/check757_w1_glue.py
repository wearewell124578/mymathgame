"""Local audit of Erdos #757 W=1, Appendix C. Python standard library.

Each unspecified edge at a vertex known to have degree two is replaced
by a pendant edge. This preserves the tested degrees while discarding
possible extra obstructions to marking. Only the vertices whose degree
can change during gluing need to be tested.
"""
from collections import Counter
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def visible_marks(edges, touched):
    deg = Counter(v for e in edges for v in e)
    adj = {v: set.union(*(e for e in edges if v in e)) - {v} for v in deg}
    def eligible(v):
        if deg[v] != 2:
            return False
        one, two = [e - {v} for e in edges if v in e]
        return all(y not in adj[x] and adj[x] & adj[y] == {v}
                   for x in one for y in two)
    return {v for v in touched if eligible(v)}, adj


def leaf_edge(a, b, single):
    edges = [set(('s', a, b))]
    if not single:
        for v in (a, b):
            edges.append({v, v+'1', v+'2'})
    return edges


def second_blocks():
    yield 'single', leaf_edge('b', 'd', True), 'bd'
    yield 'usual', leaf_edge('b', 'd', False), 'bd'
    extra = [{'u', 'u1', 'u2'}, {'u', 'u3', 'u4'}]
    yield 'off', leaf_edge('b', 'd', False)+extra, 'bdu'
    eight = ['atb', 'acd', 'aef', 'bce', 'dfk']
    for s, candidates in [('t', 'bk'), ('k', 'tdf')]:
        yield 'eight_'+s, [set(e.replace(s, 's')) for e in eight], candidates


def check():
    counts = Counter()
    for single in (True, False):
        Y = leaf_edge('x', 'y', single)
        for tag, B, available in second_blocks():
            if single and tag.startswith('eight'):
                continue  # X would have only fourteen vertices.
            for k in (1, 2):
                for ys in combinations('xy', k):
                    for bs in combinations(available, 4-k):
                        designated = set(ys+bs)
                        for other in sorted(designated-{ys[0]}):
                            arm = {ys[0], other}
                            arms = [arm|{'q'}, (designated-arm)|{'r'}]
                            edges = Y+B+[set('pqr')]+arms
                            if any(len(a&b) > 1 for a,b in combinations(edges, 2)):
                                continue
                            assert max(Counter(v for e in edges for v in e).values()) <= 3
                            marked, adj = visible_marks(edges, designated|set('pqrs'))
                            for a,b in combinations(marked, 2):
                                assert b in adj[a] or adj[a]&adj[b], (tag, arms, a, b)
                            counts[tag] += 1
    assert counts == Counter(single=4, usual=4, off=20, eight_t=2, eight_k=10)
    print('W=1: gluing, visible mark candidates PASS', dict(counts))


if __name__ == '__main__':
    check()
