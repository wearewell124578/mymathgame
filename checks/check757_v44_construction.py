"""Erdos 757 v44. Exact checks for the random edge-deletion estimate and its layers."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb

P,R = Q(3,8),Q(5,8)
B = Q(1,3)
C = Q(17,250)
A = Q(71,125)  # 0.568
K = Q(27,125)  # 0.216
D = 18


def binomial(n,k,p):
    if not 0<=k<=n: return Q(0)
    return comb(n,k)*p**k*(1-p)**(n-k)


def probabilities(d):
    # Upon seeing k retained neighbors at the pivot, keep the pivot with a_k.
    a=[Q(1)]
    remain=B
    for k in range(1,d+1):
        z=binomial(d-1,k-1,R)*R
        a.append(min(Q(1),remain/z))
        remain-=z*a[-1]
    assert remain==0 and all(0<=v<=1 for v in a)
    assert all(x>=y for x,y in zip(a,a[1:]))
    assert sum(a[k]*binomial(d-1,k-1,R)*R for k in range(1,d+1))==B
    return sum(a[k]*binomial(d,k,R) for k in range(d+1))


prob=[Q(1)]+[probabilities(d) for d in range(1,D+1)]
f=[Q(1)]
for d in range(1,D+1):
    q=d*(1+B*(d-2))
    f.append((prob[d]+q*f[-1])/(1+B*d+q))
f.append(Q(0))


def F(d,x):
    return x*f[d]-(1-x)*C*d/2


def increment(d,x):
    return F(d-1,x)-F(d,x)


def slack(d,x):
    return prob[d]*x-(1+B*d)*F(d,x)+d*(1+B*(d-2))*increment(d,x)


def check_potential():
    assert all(f[t]>=f[t+1] for t in range(D+1))
    for x in [0,1]:
        assert F(0,x)==x
        assert all(increment(d,x)>=0 for d in range(1,D+2))
        assert all(increment(d,x)>=increment(d+1,x) for d in range(1,D))
        assert all(F(d,x)>=A*x-C*d/2 for d in range(D+2))
        assert all(slack(d,x)==(1-x)*d*C*(1+B*(d-1)) for d in range(1,D+1))
    count=0
    for d,e in product(range(1,D+1),repeat=2):
        for x,y in product([0,1],repeat=2):
            lhs=slack(d,x)/d+slack(e,y)/e
            rhs=B*(d-e)*(increment(d,x)-increment(e,y))
            assert lhs>=rhs
            count+=1
    minimum=min((f[d]+C*d/2,d) for d in range(D+2))
    print('Weighted edge checks',count,'minimum f(d)+Cd/2 at d =',minimum[1],
          'value',float(minimum[0]),'PASS')


def sliced(d,k):
    return sum(binomial(k,j,R)*f[d-k+j] for j in range(k+1))


def check_prices():
    assert 1-A==2*K and P+C==Q(443,1000)
    assert C*(D+1)/2>=R
    assert 1-A+K/20<=P+C
    assert Q(4,9)-P-C==Q(13,9000)
    assert Q(4,9)-(1-A)==Q(14,1125)
    assert Q(4,9)-P-Q(3471,50000)==Q(11,450000)
    worst=max((R*(1-f[d])-C*d/2,d) for d in range(D+2))
    assert worst[0]<=K
    for d in range(D+1):
        for k in range(d+1):
            assert sliced(d,k)>=f[d]
            if d>=13 and d==k: assert R*(1-sliced(d,k))<=C*d/2
    assert R*(1-sliced(12,12))>C*12/2
    assert R*(1-sliced(14,14))<=C*14/2-Q(1,25)
    print('Frontier loss largest at d =',worst[1],'value',float(worst[0]))
    for d in (12,13,14,18):
        print('full frontier degree',d,'H(d,d)',float(sliced(d,d)),
              'excess',float(R*(1-sliced(d,d))-C*d/2))
    print('Repeated-layer prices and degree test PASS')


def sanity():
    # Directly enumerate bond states and weighted independent sets on a 4-cycle
    # and a 5-cycle with one pendant edge.
    for n,E in [
        (4,[(i,(i+1)%4) for i in range(4)]),
        (6,[(i,(i+1)%5) for i in range(5)]+[(3,5)]),
    ]:
        d=[sum(i in e for e in E) for i in range(n)]
        X=[Q((7*i+4)%11,10) for i in range(n)]
        expected=Q(0)
        for mask in range(1<<len(E)):
            edges=[(1<<u)|(1<<v) for j,(u,v) in enumerate(E) if mask>>j&1]
            h=max(sum(X[v] for v in range(n) if S>>v&1)
                  for S in range(1<<n) if all((S&e)!=e for e in edges))
            expected+=h*R**len(edges)*P**(len(E)-len(edges))
        assert expected>=sum(F(deg,w) for deg,w in zip(d,X))
    print('Small weighted graph sanity checks PASS')


if __name__=='__main__':
    if not __debug__: raise SystemExit('Please run without -O')
    check_potential()
    check_prices()
    sanity()
