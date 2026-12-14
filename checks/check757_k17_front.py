"""Draft 39, sections 2-4. Integer Phi, and W=1 appendix.
Checks arithmetic and small geometry. Does not certify induction.
Use CPython 3, assertions enabled. No dependencies.
"""
from collections import Counter
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def delta(n,m,c,tau,loss=0):
    w = 6*n+5*m+c-24*tau
    z = 3*n+4*m+2*c-15*tau
    phi = 17*w-3*z+c+loss
    assert phi==93*n+73*m+12*c-363*tau+loss
    return w,z,phi


def f(*args):
    return delta(*args)[2]


def star(j,b,i=0,used=1,loss=1):
    return f(-1-i,-j,b-1,-used,loss)


def arithmetic():
    assert [star(3,b) for b in range(1,7)]==[52,64,76,88,100,112]
    assert [star(2,b) for b in range(1,5)]==[125,137,149,161]
    assert [star(2,b,0,0) for b in range(1,5)]==[-238,-226,-214,-202]
    assert [star(1,b,0,0) for b in (1,2)]==[-165,-153]
    assert [star(j,2*j,0,0) for j in (1,2,3)]==[-153,-202,-251]
    assert [f(0,-1,b-1,0,1) for b in (1,2,3)]==[-72,-60,-48]
    assert [f(n,m,0,1,l) for n,m,l in ((1,1,2),(1,1,1),(2,2,3),
                                        (1,2,4),(0,1,3))]==[
                                            -195,-196,-28,-120,-287]
    assert 62+star(3,6)==174<2*153 and 62+star(3,3)<153
    assert 62+star(3,6,2)<0
    assert 89+star(2,4)<2*153 and 89+star(2,2,1)<153
    assert 28+star(2,2)==165 and 28+star(2,1)==153
    assert 35+star(3,2,1)==6 and 35+star(2,2)==172
    assert 35+star(2,1)+star(1,2,0,0)==7
    assert delta(-2,-3,1,-1)==(-2,-1,-30)
    assert 59+star(2,2)==196 and star(2,1,2)==-61
    assert 224+star(1,1,0,0)==59 and 226+star(1,1,0,0)==61<62
    for top in (87,89):
        assert top+star(2,2)==top+137 and top+star(2,1,2)<30
        assert top-48<59 and top-60<30 and top<93-3
    assert 66+112-186<0 and 66-61==5
    assert delta(-3,-2,0,-1)==(-4,-2,-62)
    assert star(1,1,1,0)==-258 and 226+28==254
    for b in range(1,5):
        assert f(-3,-3,b-1,-2,2)==218+12*b
        if b>=2:
            assert 62+218+12*b<153*b
    assert f(6,3,1,2)==63
    assert delta(-3,-2,0,-1,3)==(-4,-2,-59)
    assert 25+64==89 and 89+125-195==19 and 89-72==17
    assert 25+230==255
    assert [255+star(2,b,0,0) for b in range(1,5)]==[17,29,41,53]
    assert delta(-7,-6,0,-3)==(0,0,0)
    assert delta(-4,-5,0,-2,1)==(-1,-2,-10)
    assert 20-10==10 and 10-7==3
    assert f(-2,-3,1,-1,5)==-25
    assert 78+125-195==8 and 78-72==6 and 78-73-3==2
    assert 10+star(3,1)+f(-3,-3,0,-2,2)==292
    assert 292-258==34
    assert [292+star(2,b,0,0) for b in range(1,5)]==[54,66,78,90]
    assert delta(-1,-2,1,0,1)[0]==-15
    # Independent W=1 appendix uses the OLD potential.
    assert 65+245-99==211 and 18*5-3*4==78 and 18*4-3*2==66
    print("Integer Phi Sections 2-4 PASS")


def marked_candidates(edges, touched):
    degree = Counter(v for edge in edges for v in edge)
    adjacent = {v: set().union(*(e for e in edges if v in e)) - {v}
                for v in degree}
    def eligible(v):
        if degree[v] != 2:
            return False
        left, right = [e - {v} for e in edges if v in e]
        return all(y not in adjacent[x] and adjacent[x] & adjacent[y] == {v}
                   for x in left for y in right)
    candidates = sorted(v for v in touched if eligible(v))
    for x, y in combinations(candidates, 2):
        assert y in adjacent[x] or adjacent[x] & adjacent[y], (edges, x, y)
    return ''.join(candidates)


def w1_geometry():
    # Truncate A to teu, tfv, huv and B to its forced leaf edge ijk.
    # Each touched point has full visible local degree at least two.
    # Extra edges in the actual graph cannot create a markable pair here.
    core = list(map(set, ['teu', 'tfv', 'huv', 'ijk']))
    total = Counter()
    for pos, opp in [('th', 'ef'), ('ef', 'th')]:
        cases = [('both_cross', ['z'+pos[0]+'i', 'z'+pos[1]+'j'], opp+'k')]
        for r in opp:
            incident = ['z'+pos, 'z'+r+'i']
            cases.append(('one_B', incident, opp+'j'))
            cases.append(('two_B', incident, opp.replace(r, '')+'jk'))
        for tag, incident, others in cases:
            for d in others:
                new = list(map(set, incident + ['pqr', 'qz'+d,
                                                'r'+others.replace(d, '')]))
                edges = core + new
                if any(len(e & f) > 1 for e, f in combinations(edges, 2)):
                    continue
                deg = Counter(v for edge in edges for v in edge)
                if max(deg.values()) > 3:
                    continue
                touched = set.union(*new) - {'p'}
                assert all(deg[v] >= 2 for v in touched)
                result = marked_candidates(edges, touched)
                total[tag] += 1
    assert all(total[x] > 0 for x in ('both_cross', 'one_B', 'two_B'))
    print('W=1 K22 geometry PASS', dict(total))


if __name__ == '__main__':
    arithmetic()
    w1_geometry()
