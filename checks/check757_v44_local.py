"""Draft 44. Independent profile, potential and window checks."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product


def g(n, m, t):
    return 35*n + 24*m - 129*t


def tags(n, m, t):
    return 6*n + 5*m + 1 - 24*t, 3*n + 4*m + 2 - 15*t


def change(X, n, m, t):
    a, b, c = X
    return a+n, b+m, c+t


def allowed(B, second):
    n, m, t = B
    w, z = tags(*B)
    if m < 1 or n-m < 2 or n > 2*m+1 or min(w, z, 8*w-3*z) < 0:
        return False
    if g(*B) < 2*(n-m-2):
        return False
    if w == 0 and n not in (3, 10, 17):
        return False
    if w == 1 and (n, z) != (14, 2):
        return False
    if (w, z) == (2, 4) and n != 25:
        return False
    if B in ((43, 40, 19), (47, 45, 21)):
        return False
    if second and B == (50, 46, 22):
        return False
    return True


@lru_cache(None)
def profiles(X, cmax, second=False):
    n, m, t = X
    cap = g(*X)
    blocks = []
    for a in range(3, n+1):
        for d in range(2, min(n-m, a-1)+1):
            b = a-d
            for k in range(1, min(t, b)+1):
                B = (a, b, k)
                if g(*B) <= cap and allowed(B, second):
                    blocks.append(B)

    def visit(N, M, T, start, path):
        if N == M == T == 0:
            yield path
            return
        if min(N, M, T) <= 0 or N-M < 2 or g(N, M, T) < 0 or len(path) == cmax:
            return
        for j in range(start, len(blocks)):
            a, b, k = B = blocks[j]
            if a > N:
                break
            yield from visit(N-a, M-b, T-k, j, path+(B,))
    return tuple(visit(n, m, t, 0, ()))


def sizes(X, cmax=4, second=False, exactly=False):
    return {tuple(B[0] for B in p) for p in profiles(X, cmax, second)
            if not exactly or len(p) == cmax}


def candidates(X, cmax, second):
    return {(B[0], *tags(*B)) for p in profiles(X, cmax, second)
            if len(p) == cmax for B in p
            for w, z in [tags(*B)] if 18*w-3*z >= 66}


def tables():
    for second, X in enumerate([(50,46,22), (54,51,24)]):
        D = change(X, -4, -4, -2)
        E = change(D, 0, -1, 0)
        J = change(X, -1, -3, -1)
        G = change(X, -3, -6, -2)
        U = change(J, -3, -3, -2)
        V = change(U, -1, -2, 0)
        assert [g(*B) for B in (X,D,E,J,G,U,V)] == [
            i+2*second for i in [16,38,14,38,25,119,36]]
        assert tags(*X) == (3+second,6+2*second)
        assert tags(*G) == (3+second,3+2*second)
        assert sizes(E, 4, second) == [{(10,36)}, {(14,36),(25,25)}][second]
        assert sizes(change(X, 3, 1, 1), 2, second, True) == [
            {(3,50),(17,36)}, {(3,54)}][second]
        assert sizes(J, 2, second, True) == [
            {(3,46),(8,41),(10,39),(12,37),(13,36),(14,35),(15,34),
             (17,32),(19,30),(23,26),(24,25)},
            {(3,50),(8,45),(10,43),(12,41),(14,39),(17,36),
             (19,34),(23,30),(25,28)}][second]
        assert sizes(change(J,0,-1,0),3,second) == [
            {(3,10,36),(10,14,25)},
            {(17,36),(3,14,36),(3,25,25),(14,14,25)}][second]
        assert sizes(G,2,second,True) == [
            {(3,44),(10,37),(14,33),(17,30),(22,25)},
            {(3,48),(10,41),(14,37),(15,36),(17,34),(25,26)}][second]
        assert candidates(V, 2, second) == [
            {(20,4,2),(28,6,6),(31,5,4),(35,6,6),(42,6,6)},
            {(13,4,2),(24,5,4),(32,7,8),(34,5,7),
             (35,6,6),(39,7,8),(41,5,7),(46,7,8)}][second]
        assert candidates(V, 3, second) == [
            {(6,4,2),(10,5,4),(17,5,4),(21,6,6),
             (28,6,6),(32,7,8),(34,5,7),(39,7,8)},
            {(10,5,4),(21,6,6),(32,7,8),(34,5,7),(43,8,10)}][second]
        assert sizes(change(V,0,-1,0),3,second) == [
            {(3,17,25),(10,10,25),(14,14,17)},
            {(3,10,36),(10,14,25)}][second]
        assert sizes(change(V,-2,-3,-1),2,second,True) == [
            {(3,40),(10,33),(14,29),(17,26)},
            {(3,44),(10,37),(14,33),(17,30),(22,25)}][second]
        assert g(*change(X,-5,-6,-3)) == 84+2*second
        assert g(*change(X,-8,-8,-4)) == 60+2*second
        assert g(*change(X,-7,-9,-4)) == 71+2*second
        assert change(X,-8,-10,-4) == [(42,36,18),(46,41,20)][second]
    for H in [(45,42,20),(48,43,21),(49,47,22),(52,48,23),(51,44,22),
              (55,49,24),(47,39,20),(44,38,19)]:
        assert not sizes(H, (H[0]-H[1])//2)
    assert sizes((46,42,20),2,False,True) == {
        (3,43),(10,36),(12,34),(14,32),(21,25),(23,23)}
    assert candidates((46,42,20),2,False) == {
        (10,5,4),(21,6,6),(32,7,8),(34,5,7),(43,8,10)}
    assert (g(47,44,20),g(46,42,20),g(50,47,22)) == (121,38,40)
    assert change((56,54,25),-2,-3,-1) == (54,51,24)
    print("Both rounds: block sizes, four-endpoint candidates and potentials passed")


def allocations():
    # The entries are owner indices of the six positions in the three pairs.
    for count in (2,3):
        for row in product(range(count), repeat=6):
            if count == 2 and len(set(row)) < 2:
                continue
            if count == 3 and set(Counter(row).values()) != {2}:
                continue
            pairs = [row[i:i+2] for i in range(0,6,2)]
            if count == 3:
                assert any(len(set(q)) == 3 for q in product(*pairs))
            else:
                assert any(max(Counter(q).values()) <= 2 for q in product(*pairs, (0,1)))
    print("Assignments of pairs to components passed")


def window():
    for n in range(4,13):
        def x(j): return ("x",j%n)
        def p(j): return ("p",j%n)
        def t(j): return ("t",j%n)
        E = [{x(j),p(j-1),p(j)} for j in range(4)]
        L = [{x(j),x(j+1),t(j)} for j in range(-1,4) if j >= 0 or n > 4]
        assert len(E+L) == (8 if n == 4 else 9)
        assert all(e & {t(1),x(0),p(1),x(3)} for e in E+L)
        if n > 4:
            assert all(e & {x(0),p(1),p(3),t(2),t(1),t(3)} for e in E+L)
            period_two = {(2*i)%n for i in range(n)}
            assert (1 not in period_two and len(period_two) <= 3) == (n == 6)
    print("Mixed cycles, including the two coincident positions, passed")


def dual():
    X = (54,51,24)
    H = change(X,-3,-6,-2)
    G = change(H,-3,-6,-2)
    assert H == (51,45,22) and G == (48,39,20) and g(*G) == 36
    assert 8*4-3*5+7-6-8 == 10
    assert sizes((54,46,23),2,True,True) == {
        (3,51),(10,44),(14,40),(17,37),(25,29)}
    assert {tuple(b[0] for b in p) for p in profiles((50,42,21),2,True)
            if len(p)==2 and all(b[0]==3 or g(*b)>=24 for b in p)} == {
                (3,47),(6,44),(9,41)}
    assert {tuple(b[0] for b in p) for p in profiles((47,40,20),3,True)
            if len(p)==3 and max(g(*b) for b in p)>=24} == {(3,3,41)}
    assert [g(*x) for x in ((47,41,20),(46,39,19),(44,38,18),
                            (44,38,19),(43,36,18),(42,37,18))] == [
        49,95,130,1,47,36]
    assert g(43,39,19) == -10
    assert sizes(G,2,True,True) == {
        (3,45),(8,40),(10,38),(12,36),(14,34),(15,33),(17,31),
        (19,29),(22,26),(23,25)}
    assert candidates(G,2,True) == {
        (31,5,4),(38,5,4),(45,5,4),(34,4,2)}

    def designated(b):
        w,z = tags(*b)
        return (w in (0,1) or (w,z) == (2,4)
                or (w,z) == (3,6) and b[0] == 36
                or (w,z) == (2,1) and b[0] > 8
                or (w,z) == (3,3) and b[0] >= 19
                or (w,z) == (4,5) and b[0] >= 23)

    triples = [p for p in profiles(G,3,True) if len(p)==3]
    assert len(triples)==29
    assert all(sum(map(designated,p)) >= 2 for p in triples)
    assert all((w,z) in {(4,2),(5,4),(6,6)}
               for n,w,z in candidates(G,3,True))
    assert sizes((48,38,20),3,True) == {(14,17,17)}
    print("Double deletion: hats and all 29 three-component profiles passed")


def leaves():
    V = (44,34,18)
    assert sizes((46,36,19),2,True) == {(3,43),(10,36),(17,29)}
    assert sizes((41,32,17),3,True) == {(10,14,17)}
    assert sizes(V,2,True) == {
        (44,),(3,41),(8,36),(10,34),(14,30),(15,29),(17,27),(22,22)}
    assert candidates(V,2,True) == {(27,4,2),(34,4,2),(41,4,2)}
    assert all((w,z) in {(4,2),(5,4)} for n,w,z in candidates(V,3,True))
    assert sizes((42,31,17),3,True) == {
        (3,3,36),(3,10,29),(3,17,22),(8,17,17),(10,10,22),(10,15,17)}
    assert sizes((44,33,18),3,True) == {(10,17,17)}
    assert sizes((45,37,19),3,True) == {
        (3,17,25),(10,10,25),(14,14,17)}
    assert [g(*x) for x in ((45,36,18),V,(44,35,18),(43,33,17))] == [
        117,34,58,104]
    # The 14-point block has at most two disjoint closed neighborhoods.
    assert 7-1 > 14//5 and 7-3-1 > 1 and 6-1-2 > 1
    X = (54,51,24)
    assert change(X,-4,-6,-3) == (50,45,21)
    assert g(*change(X,-15,-17,-7)) == -12
    assert g(*change(X,-15,-18,-8)) == 93
    assert 9*4*2 > 2*(51-18)
    print("Leaf obstruction, surviving marks and nine-center counts passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    tables()
    allocations()
    window()
    dual()
    leaves()
