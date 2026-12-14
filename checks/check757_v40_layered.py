"""Exact certificates for the finite cases of the mixed recursive class."""
from itertools import combinations, permutations
from functools import lru_cache
from fractions import Fraction as Q
from math import comb, ceil

def oldtypes(U=5):
    T=[[] for _ in range(U+1)]
    for d in range(2,U+1):
        pairs=[(x,y) for x in range(d) for y in range(x)]
        seen=set()
        for k in range(1,d+1):
            for F in combinations(pairs,k):
                Ns=[set() for i in range(d)]
                for x,y in F:Ns[x].add(y);Ns[y].add(x)
                if any(len(Ns[x]&Ns[y])>=1+int(y not in Ns[x]) for x,y in pairs):continue
                key=min(tuple(sorted(tuple(sorted((p[x],p[y]))) for x,y in F)) for p in permutations(range(d)))
                if key in seen:continue
                seen.add(key)
                E=tuple((x,y,d+j) for j,(x,y) in enumerate(F))
                T[d].append((d+k,E,'G'+str(key)))
        for j in range(2,d):
            for n,E,tag in T[j]:
                F=tuple(tuple(x+d for x in e) for e in E)+tuple((0,i+1,d+i) for i in range(j))
                T[d].append((d+n,F,'S'+str(d-j-1)+'('+tag+')'))
        if d==5:
            for a in [0,1]:
                for b in range(a+1):
                    E=((5,6,7),(8,9,10))
                    X=[0,1,2];Y=[0,3,4]
                    X[0],X[a]=X[a],X[0];Y[0],Y[b]=Y[b],Y[0]
                    E+=((X[0],X[1],5),(X[0],X[2],6),(Y[0],Y[1],8),(Y[0],Y[2],9))
                    T[d].append((11,E,'D'+str(a)+str(b)))
    return T

@lru_cache(None)
def hit(E):
    if not E:return (0,)
    T={c|1<<x for x in E[0] for c in hit(tuple(e for e in E if x not in e))}
    return tuple(sorted(c for c in T if all(c&t!=t for t in T if t!=c)))


def certificate(n,E,d,tag,steps=6,k=4):
    p=13
    den=40
    r=den-p
    D=den**(d+1)
    pD=p*D//den
    states=[]
    for z in range(2**d):
        s=z.bit_count()
        freq=r**(1+s)*p**(d-s)+(pD if not z else 0)
        choices={c|z for c in hit(E)}
        if z:
            choices.update(c|(1<<n) for c in hit(E))
        states.append((freq,sorted(choices)))
    assert sum(f for f,_ in states)==D
    masks={c:[j for j in range(n+1) if c>>j&1] for _,A in states for c in A}
    for z,(_,A) in enumerate(states):
        for c in A:
            assert all(any(c>>j&1 for j in e) for e in E)
            assert c>>n or c&z==z
            assert not(c>>n and z==0)
    freq_sum=[0]*(n+1)
    for t in range(1,steps+1):
        w=[max(0,min(k*D,k*D//2+v-(t-1)*pD)) for v in freq_sum[:n]]+[k*D]
        cost={c:sum(w[j] for j in bits) for c,bits in masks.items()}
        for f,A in states:
            best=min(A,key=cost.__getitem__)
            for j in masks[best]:
                freq_sum[j]+=f
        loss=freq_sum[n]+sum(max(0,v-t*pD) for v in freq_sum[:n])
        if loss*80<=9*n*t*D:
            return t,Q(loss,n*t*D)
    raise ValueError((tag,t,Q(loss,n*t*D)))

def equal_weight_checks():
    p,r,beta=Q(13,40),Q(27,40),Q(9,80)
    assert p+r==1 and r==6*beta and p+beta==Q(7,16)
    assert beta/(Q(4,9)-p)==Q(81,86)
    assert 2*(Q(1,3)-p)+Q(2,5)-p==Q(11,120)<beta
    s=Q(3,5)
    assert 1-5*s**3==Q(-8,100)
    assert 2-5*s**3*(1+Q(4,5))==Q(56,1000)
    assert 3-5*s*(1-Q(2,5)*(1-s**2))==Q(768,1000)
    assert 4-5*s==1
    assert 5*s**3/10==Q(108,1000)
    assert 5*s**5*Q(9,20)>Q(17,100)
    assert 6*Q(768,1000)>4
    assert 5*Q(7,8)>4
    remaining=[]
    for e in range(5):
        for t in range(5):
            for a in range(max(0,e-1)+1):
                mu=(a+3)//4
                g0=2*e-2*a-t+5*mu+max(0,3*t-3*e+2*a)
                assert g0>=e-Q(4,3)*a+5*mu>=Q(7,8)*e
                if g0>4:continue
                assert not a
                if 1<=e+t<=4:
                    if 3*t+2<=4:assert not t
                if e+t==5:assert 3*t>4
                if e+t>=6:
                    remaining.append((e,t))
                    assert (7*e+4)//2==4*e
    assert remaining==[(3,3),(4,4)]
    print("Exact arithmetic and terminal count ranges OK")

def tail_gap(p,k):
    r=1-p
    return max([Q(0)]+[
        sum(comb(k,i)*(r**(i+1)*p**(k-i)-p**i*r**(k-i))
            for i in range(j,k+1)) for j in range(1,k+1)])

def star_couplings():
    p=Q(1,3)
    assert (1-p)**2-p==Q(1,9)
    expected=[Q(1,9),Q(5,27),Q(19,81),Q(23,81),Q(77,243)]
    for k,b in enumerate(expected,1):
        assert tail_gap(p,k)==b<=k*Q(1,9)
    assert 6*Q(1,9)>=1-p
    lo=Q(347296,1000000)
    hi=Q(347297,1000000)
    poly=lambda x:1-3*x+x**3
    assert poly(lo)>0>poly(hi)
    assert ((1-lo)**2-lo)/(Q(4,9)-hi)<Q(811,1000)
    assert Q(347,1000)<lo<hi<Q(348,1000)
    x=Q(348,1000)
    assert (1-x)**2-x>Q(77,1000)
    assert 9*Q(77,1000)>Q(653,1000)
    p=Q(347,1000)
    assert (1-p)*(1-p**2)-(1-(1-p)**2)<(1-x)**3-x**2
    # The following cubic identity is tested on four distinct rational arguments.
    for z in [Q(0),p,x,Q(1)]:
        assert 2*((1-z)**2-z)-((1-z)**3-z**2)==poly(z)
    for k,b in enumerate([195,248,272,313,331,363],3):
        assert ceil(1000*tail_gap(p,k))==b<77*k
    print("Exact star-coupling inequalities OK")

if __name__=="__main__":
    T=oldtypes()
    assert [len(a) for a in T]==[0,0,1,3,9,26]
    for d in range(2,6):
        stats=[sum(tag.startswith(prefix) for n,E,tag in T[d]) for prefix in "GSD"]
        rounds=[]
        for n,E,tag in T[d]:
            t,q=certificate(n,E,d,tag)
            assert q<=Q(9,80)
            rounds.append(t)
            print("d",d,"n",n,"rounds",t,"loss/n",q,tag)
        assert stats+[max(rounds)]=={
            2:[1,0,0,6],3:[2,1,0,4],4:[5,4,0,4],5:[10,13,3,5]}[d]
    print("All 39 certificates OK")
    equal_weight_checks()
    star_couplings()
