"""Arithmetic of the v37 signal lemmas. Python 3.10+, no third-party packages."""
from itertools import combinations_with_replacement, combinations, product

if not __debug__:
    raise RuntimeError("Run without -O")


def row(n,d,t):
    D = 4*n-9*t
    g = 83*n+57*(n-d)-306*t
    assert g == 4*n+34*D-57*d
    return (n,d,t,D,g)


def profiles():
    # All connected parameter candidates (order, defect, gamma, D).
    a = []
    for n in range(3,53):
        for d in range(2,n):
            for t in range(1,n-d+1):
                _,_,_,D,g = row(n,d,t)
                F0 = 117*n+93*(n-d)+15-459*t
                assert 2*F0 == 3*g-15*(d-2)
                if F0 >= 0 and g <= 14:
                    a.append((n,d,g,D))
    assert sorted(a) == [(3,2,0,3),(10,3,5,4),(14,2,10,2),(17,4,10,5),
                         (38,2,4,-1),(45,3,9,0),(49,2,14,-2),(52,4,14,1)]
    def blocks(n,d,g):
        return {tuple(x[0] for x in C) for k in range(1,d//2+1)
                for C in combinations_with_replacement(a,k)
                if tuple(map(sum,zip(*C)))[:3] == (n,d,g)}
    assert blocks(44,6,4)=={(3,3,38)}
    assert blocks(51,7,9)=={(3,3,45),(3,10,38)}
    assert blocks(52,4,14)=={(52,),(3,49),(14,38)}
    assert blocks(48,5,9)=={(3,45),(10,38)}
    print("connected candidates",a)
    # Cases for matching four deleted edges into three components.
    types=[p for p in product(range(3),repeat=2) if p[0]<=p[1]]
    for pattern in combinations_with_replacement(types,4):
        if min(sum(i in p for p in pattern) for i in range(3)) < 2:
            continue
        if any(sorted(choice)==[0,1,2,2] for choice in product(*pattern)):
            continue
        assert any(pattern.count((u,u))==2 and pattern.count(tuple(i for i in range(3) if i!=u))==2
                   for u in (0,1))


def costs():
    assert 306-83-57==166 and 306-83-114==109
    assert 56+109<166 and 196-140<=56
    assert 56+26==82 and 82+109<197
    assert 118+140-57*3==87<166 and 118+140-57*4==30<=56
    assert 92+52<166 and 92+26==118 and 118+52<197
    assert 118-5-83==30 and 118-2*5<109
    assert 113+52==165<166 and 165-83==82
    assert 71+26==97 and 97+52<197
    assert 14+52+57<140
    assert 128+52==180 and 180-166==14
    assert 128+140-57*4==40 and 128+140-57*3==97
    assert 154+52==206 and 206-140==66
    assert 66+109==175 and 175-166==9 and 175<83+140
    assert 154+140-57*3==123 and 154+140-57*4==66
    groups=[0,0,1,1,2]
    for subset in combinations(range(5),4):
        assert any(all(groups[x]!=groups[y] for x in pair
                       for y in subset if y not in pair)
                   for pair in combinations(subset,2))


def targets():
    assert [(n,d) for n in range(3,52) for d in range(2,n) if (4*n-1)%9==0
            and 4*n+34-57*d>56]==[(43,2)]
    assert [d for d in range(2,52) if 4*52+34-57*d>56]==[2,3]
    assert 4*40-68-114<0
    for target in [(43,2,19,1,92),(52,3,23,1,71),(52,2,23,1,128),
                   (50,2,22,2,154),(49,2,21,7,320),(48,4,21,3,66),
                   (51,4,22,6,180),(52,4,23,1,14),(48,5,21,3,9)]:
        assert row(*target[:3])==target
    # With three marked leaves, add one leaf for each missed pair.
    for t in range(21,25):
        for hit in range(4):
            if t==21 and hit or t==22 and hit==3:
                continue
            assert t+3-hit>=23
            if t+3-hit==23:
                assert 3-hit<=1
    print("v37 signal parameters PASS")


if __name__=="__main__":
    profiles()
    costs()
    targets()
