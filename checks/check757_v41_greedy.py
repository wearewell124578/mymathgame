"""第四十一稿 三层随机贪心。仅用 Python 3.10+ 标准库，无浮点运算。"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import lcm

N = 4096
S = 10**11
K = 36
ONE = [F(1)]
Q = F(556, 1000)
ALPHA = F(146, 1000)
DELTA = F(1, 2000)
EXTRA = F(1, 500)


def mul(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i+j] += x*y
    return c


def one_minus(a):
    return [1-a[0]] + [-u for u in a[1:]]


def power(a, k):
    b = ONE
    for _ in range(k):
        b = mul(a, b)
    return b


def primitive(a):
    return [F(0)] + [u / i for i, u in enumerate(a, 1)]


def integral(a):
    return sum(primitive(a))


G = {i: primitive(power([F(1), F(0), F(-1)], i - 1)) for i in range(1, 5)}


def branch(i, j, k):
    return primitive(power(one_minus(mul(G[j], G[k])), i-1))


f = branch(3, 3, 3)
A = power(one_minus(mul(f, f)), 3)
H = integral(A)


def grid(poly):
    """各中点上的精确有理值，分母统一。"""
    den = lcm(*(c.denominator for c in poly))
    coef = [int(c * den) * (2*N)**(len(poly)-1-i) for i, c in enumerate(poly)]
    den *= (2*N)**(len(poly)-1)
    for u in range(1, 2*N, 2):
        a = 0
        for b in reversed(coef):
            a = u*a + b
        assert 0 <= a <= den
        yield a, den


def neglog(num, den):
    """返回 S 倍的 -log(1-(num/den)^2) 的整数下、上界。"""
    a = num*num
    b = 2*den*den - a
    assert 3*a <= 2*b
    lo, hi = S*a//b, (S*a+b-1)//b
    s, t = lo*lo//S, (hi*hi+S-1)//S
    low = high = 0
    for h in range(1, 2*K, 2):
        low += 2*lo//h
        high += (2*hi+h-1)//h
        lo, hi = lo*s//S, (hi*t+S-1)//S
    return low, high+1


def weight():
    for a, b in grid(f):
        c, d = (b*b-a*a)**3, b**6
        yield S*c//d, (S*c+d-1)//d


W = list(weight())


def leaf_upper():
    """按偶次单项式精确积分。将 log 2 换成下界时先合并系数。"""
    assert not any(A[1::2])
    odd = F(0)
    total = F(0)
    for i, a in enumerate(A[::2]):
        odd += F(1, 2*i+1)
        total += 2*a*odd/(2*i+1)
    log2_lower = sum(F(2, (2*r+1)*3**(2*r+1)) for r in range(15))
    return total - 2*H*log2_lower


@lru_cache(None)
def moment(i, j, k):
    """J(i;j,k) = integral A * (-log(1-F(i;j,k)^2))."""
    if j > k:
        return moment(i, k, j)
    if i == 1:
        return F(0), leaf_upper()
    p = branch(i, j, k)
    assert sum(p)**2 <= F(4, 5)
    low = high = 0
    for (w, W0), (a, b) in zip(W, grid(p)):
        x, y = neglog(a, b)
        low += w*x
        high += W0*y
    error = F(400, 24*N*N)
    return F(low, N*S*S)-error, F(high, N*S*S)+error


def gains():
    assert H > F(556035, 10**6)
    assert F(2, 3)**(2*K+1)*2 / ((2*K+1)*(1-F(2, 3)**2)) < F(1, S)
    base = moment(3, 3, 3)[0]
    tested = []
    for edge in combinations_with_replacement(range(1, 5), 3):
        if edge.count(1) >= 2 or edge == (3, 3, 3):
            continue
        margin = F(0)
        for j in range(3):
            a, b, c = edge[j:] + edge[:j]
            margin += (3*base/a - moment(a, b, c)[1]
                       + ALPHA*(a-3)/(3*a) - DELTA*abs(a-3)/a)
        assert margin > F(1, 10000), (edge, margin)
        tested.append((margin, edge))
    assert len(tested) == 15
    margin, edge = min(tested)
    assert margin > F(183, 10**6)
    print("greedy integral floor (millionths)", (10**6*H)//1)
    print("nontrivial triples", len(tested), "least certified excess", edge,
          (10**6*margin)//1, "millionths")


def short_cycles():
    # 将 a=t*u 代入第一个积分，第二个积分限于 a<b 并加倍。
    a = b = a4 = F(0)
    for i, j, k in product(range(2), repeat=3):
        a += F((-1)**(i+j+k), 4*(1+2*k)*(3+2*i+j+2*k)*(10+j))
        a4 += F((-1)**(i+j+k), 4*(1+2*k)*(3+2*i+j+2*k)*(8+j))
        b += F((-1)**(i+j+k), 2*(3+2*i)*(5+2*i+2*j+k)*(10+k))
    d4 = sum(F(2*(-1)**j, 3*(5+j)*(8+j)*(10+j)) for j in (0, 1))
    assert (a4, d4) == (F(149, 90720), F(97, 178200))
    assert 4*(2*a4+b)+16*d4 == F(2029, 89100) < F(23, 1000)
    print("four-cycle terms", a4, b, d4, "total", 4*(2*a4+b)+16*d4)
    assert (a, b) == (F(709, 554400), F(4, 17325))
    assert 5*(2*a+b) == F(773, 55440) < F(14, 1000)
    print("five-cycle terms", a, b, "total", 5*(2*a+b))


def deletions():
    def charge(d):
        return Q - ALPHA*(d-1) + DELTA*(2*d + abs(d-3))
    assert [charge(i) for i in (2, 3, 4)] == [F(i, 2000) for i in (825, 534, 245)]
    assert charge(5)+EXTRA*11 == 0
    assert ALPHA-3*DELTA-3*EXTRA > 0
    assert Q + ALPHA + 3*DELTA < 1
    assert 3*Q + 2*ALPHA + 6*DELTA <= 2
    for d in (2, 3, 4):
        assert 3*Q + ALPHA*(3-d) + DELTA*(abs(d-3)+4+2*(d-1)) <= 2
    assert all(charge(d) == -F(44 + 289*(d-5), 2000) for d in (5, 6, 7))
    assert all(3*(54*d-212) == 162*d-636 for d in (4, 5, 6, 7))
    assert 11*47-97-2*162 < 174
    cost = F(47, 2250) + 2*F(59, 400) + F(1, 9)
    assert cost > F(825, 2000)
    assert 30 < cost/F(773, 55440) < 31
    assert 18 < cost/F(2029, 89100) < 19
    assert Q - F(5, 9) == F(1, 2250)
    assert ALPHA + 3*DELTA == F(59, 400)
    print("deletion and arithmetic checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Please run without -O or -OO")
    gains()
    short_cycles()
    deletions()
