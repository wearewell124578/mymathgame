"""Exact checks for the weighted obstruction, using only the standard library.

The sample incidence graphs below check arithmetic realization, not discrepancy.
The finite but much larger uniformly approximating graphs are proved to exist
by the simultaneous probability estimates in section 3.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb

if not __debug__:
    raise RuntimeError('Run without -O')

def check_points(V, E, roots, all_four=False):
    assert len(set(V)) == len(V)
    mids = {v for a, v, b in E}
    assert len(mids) == len(E)
    assert set(V) - mids == set(roots)
    expected = {tuple(sorted((x, z))): y for x, y, z in E}
    assert len(expected) == len(E)
    assert all(a + b == 2*c for (a, b), c in expected.items())
    assert all(len(set(e) & set(g)) <= 1 for e, g in combinations(E, 2))
    sums = {}
    actual = {}
    for a,b in combinations(sorted(V), 2):
        assert a+b not in sums
        sums[a+b] = (a,b)
    for x in V:
        if 2*x in sums:
            actual[sums[2*x]] = x
    assert actual == expected
    if all_four:
        for four in combinations(V,4):
            assert len({abs(i-j) for i,j in combinations(four,2)}) >= 5
    return len(V), len(E), len(roots)

def initial(u,r):
    y=(u+r)//2
    assert 2*y==u+r
    return [y], [(u,y,r)], [y]

def combine(u, children, pairs):
    I = [v for mid,_,_ in children for v in mid]
    E = [e for _,edges,_ in children for e in edges]
    output = []
    for i,s,j,t in pairs:
        a=children[i][2][s]
        b=children[j][2][t]
        v=(a+b)//2
        w=(v+u)//2
        assert 2*v==a+b and 2*w==u+v
        I += [v,w]
        E += [(a,v,b),(u,w,v)]
        output.append(w)
    return I,E,output

def cycle(m,t):
    return [(i, (2*i)%t, (i+1)%m, (3*i)%t) for i in range(m)]

def single_block(u, R):
    return combine(u,[initial(u,r) for r in R],cycle(len(R),1))

def arithmetic_examples():
    I,E,Y=combine(0,[initial(0,8),initial(0,800)],[(0,0,1,0)])
    assert I==[4,400,202,101]
    assert check_points([0,8,800]+I,E,[0,8,800],True)==(7,4,3)
    # Two levels have barycentric denominator dividing 2*4**2=32.
    # Equalities between pair sums hold exactly in this base-128 encoding.
    R=[32*128**i for i in range(25)]
    J=[single_block(0,R[5*i:5*i+5]) for i in range(5)]
    s1=check_points([0]+R[:5]+J[0][0],J[0][1],[0]+R[:5],True)
    assert s1==(21,15,6)
    I,E,Y=combine(0,J,cycle(5,5))
    s2=check_points([0]+R+I,E,[0]+R)
    assert s2==(111,85,26)
    # Five blocks sharing successive roots around a 5-cycle. Distinct
    # nonshared roots are encoded separately, and one vertex is isolated.
    R=[8*64**i for i in range(26)]
    I=[]; E=[]
    for i in range(5):
        local=R[5+4*i:9+4*i]
        J=single_block(R[i],[R[(i+1)%5]]+local)
        I+=J[0]; E+=J[1]
    s3=check_points(R+I,E,R)
    assert s3==(101,75,26)
    print("exact prescribed midpoints, (n,m,d):",s1,s2,s3)

def local_checks():
    num=0
    for u,x,y,v,w in product([0,1],repeat=5):
        if not (x or y or v) or not (u or v or w): continue
        assert v+w >= 1-u*(x|y)+u*w
        num+=1
    for u,r,y in product([0,1],repeat=3):
        if u or r or y:
            assert y >= (1-u)*(1-r) + u*y
    for x in [F(j,100) for j in range(101)]:
        for c in [F(j,100) for j in range(50)]:
            assert 2*(1-c)*x+c*c-(2*x-x*x)==(x-c)**2
    # Verify projection argument at a leaf by the possible signed
    # multiplicities of v and w in an equality with two terms on each side.
    for v,w in product(range(-2,3),repeat=2):
        if max(0,v)+max(0,w)>2 or max(0,-v)+max(0,-w)>2:continue
        k=abs(v)+abs(w)
        height=abs(2*v+w)
        if k==1:assert 0<height<4
        if k==2:
            assert 0<height<=4
            assert (height==4)==(abs(v)==2 and w==0)
        if k==3 and height==0: assert (v,w) in [(-1,2),(1,-2)]
        if k==4:assert height>0
    print("local coverage cases:",num,"and projection checks PASS")

def parameters():
    q=F(9,20); c=F(1,3); L=2*(1-c); eps=F(1,10**4)
    T=sum(L**(-i) for i in range(1,21))
    B=2*(1-q)+c*c*T
    assert T==3*(1-F(3,4)**20)
    err=eps*(1+(1+c*c)*T)
    bound=(1-q)**2+B*q+T*(1-c*c*q)-err
    W=B+1+2*T
    gap=bound-q*W
    assert gap==-F(59,400)+T/20-err>F(3,2000)
    for x in [F(j,100) for j in range(101)]:
        assert (1-x)**2+B*x+T*(1-c*c*x)-err-bound==(x-q)**2
    def P(x):return x**4-5*x**3+6*x**2-4*x+1
    for i in range(450000,451001):
        s=F(i,10**6)
        A=s-(1-s)**2
        assert 0<A/s<F(1,2)
        assert s*(1-2*s-A)+A*A==P(s)
    assert P(F(450299,10**6))>0>P(F(450300,10**6))
    lo,hi=F(45,100),F(451,1000)
    assert 4*hi**3-15*lo**2+12*hi-4<0
    assert (1-F(292893,10**6))**2>F(1,2)>(1-F(292894,10**6))**2
    print("gap =",gap,"weighted ratio >=",float(bound/W))
    print("q0 in (0.450299, 0.450300)")

if __name__=="__main__":
    local_checks()
    arithmetic_examples()
    parameters()
    print("weighted supplement finite checks PASS")
