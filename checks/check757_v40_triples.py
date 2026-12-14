"""Erdos #757 draft 40: adjoining a triple of the four designated vertices.
Python 3.10+, no imports from earlier drafts. Run without -O.
"""
from itertools import combinations, product
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def witnesses(triple, first=False):
    # Each designated vertex j has two incident edges with slots
    # (4*j,4*j+1) and (4*j+2,4*j+3).  x^1 is the mate of slot x.
    def slots(j):
        return [4*j] if first else range(4*j, 4*j+4)

    # The new edge is peripheral.  One old edge is all ordinary vertices.
    for x, y, z in product(*map(slots, triple)):
        yield ((x,y,z),), ((x^1,y^1,z^1),)

    # One designated vertex is the centre.
    for centre in triple:
        other = [j for j in triple if j != centre]
        for a, b in product(*map(slots, other)):
            anchors = [4*centre] if first else [4*centre, 4*centre+1]
            for x in anchors:
                for y in ([x+2] if first else [4*centre+2, 4*centre+3]):
                    yield ((x,a), (y,a^1), (x^1,b), (y^1,b^1)), ()


def overlay(state, witness):
    t, P = state
    ids, add = witness
    for part in ids:
        block = {t[i] for i in part}
        rep = min(block)
        t = tuple(rep if i in block else i for i in t)
    # Each row has four distinct neighbours. Degree cannot exceed three.
    if any(len(set(t[i:i+4])) < 4 for i in range(0,16,4)):
        return None
    counts = Counter(t)
    pairs = {frozenset(t[i:i+2]) for i in range(0,16,2)}
    if len(pairs) < 8:
        return None
    extra = {frozenset(t[i] for i in edge) for edge in P+add}
    if any(len(e) != 3 or any(p <= e for p in pairs) for e in extra):
        return None
    # Additional ordinary edges might still coincide in a future quotient.
    # Each slot class that occurs in them needs at least one extra edge.
    counts.update(set().union(*extra))
    if max(counts.values()) > 3:
        return None
    ordered = tuple(sorted(tuple(sorted(e)) for e in extra))
    for e,f in combinations(extra, 2):
        if len(e & f) == 2:
            return overlay((t,ordered), ((tuple(e^f),), ()))
    return t, ordered


def search():
    states = {(tuple(range(16)), ())}
    for i, tri in enumerate(((0,1,2),(0,1,3),(0,2,3))):
        local = tuple(witnesses(tri, i==0))
        assert len(local) == (4 if i==0 else 256)
        states = {nxt for state in states for w in local
                  if (nxt := overlay(state,w)) is not None}
        assert len(states) == (4,296,960)[i]
        print('witnesses', i+1, 'states', len(states))
    return states

if __name__ == '__main__':
    states=search()
    classes = Counter((len(set(t)),len(P)) for t,P in states)
    assert classes == Counter({(6,0):576, (9,2):384})
    for t,P in states:
        E = [set(e) for e in P]+[{i//4+16,t[i],t[i+1]} for i in range(0,16,2)]
        d = Counter(x for e in E for x in e)
        assert all(len(a & b) <= 1 for a,b in combinations(E,2))
        if not P:
            assert (len(d), len(E)) == (10,8)
            assert min(d.values()) >= 2
            continue
        assert (len(d), len(E)) == (13,10)
        assert Counter(d.values()) == Counter({2:9,3:4})
        assert not (set(P[0]) & set(P[1]))
        assert any(d[v]==3 for e in P for v in e)
        assert all(d[v]==2 for v in range(16,20))
        covers = [S for S in combinations(d,5) if max(S)>=16
                  and all(set(S) & e for e in E)]
        assert len(covers) == 19
        counts = [sum(v in S for S in covers) for v in d if d[v]==2 and v<16]
        assert sorted(counts) == [1,1,6,7,8]
    assert 9*87+6*68+12-3*339-9 > 10
    assert 234-8*87-10*68+4*339+5 == 219
    assert 219 < 241 and 219 < 268
    assert 9*81+6*63+12-3*315-9 > 9
    assert 216-8*81-10*63+4*315+5 == 203
    assert 203 < 224 and 203 < 249
    assert 9*75+6*58+12-3*291-9 > 12
    assert 203-8*75-10*58+4*291+5 == 192
    assert 192 < 207 and 192 < 230
    print("PASS: 576 tight, 384 ten-edge, five-cover multiplicities 1,1,6,7,8")
