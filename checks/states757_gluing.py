"""Verify the one-step weight inequality for all projected deletion tables.
The only inputs are the inequalities proved or cited in the note.
This script is an extra consistency check and does not replace their proofs.
"""
from itertools import combinations, product, combinations_with_replacement

if not __debug__:
    raise SystemExit("Please run without -O.")

lower=[0,1,2,2,3,4,4,5,5,6,6,7,7,8,8,9,10,10,11,11,12]
for n in range(1,21):
    assert lower[n]==((8*n+20)//15 if n not in (16,18) else {16:10,18:11}[n])


def subsets(s):
    u=s
    while u:
        yield u
        u=(u-1)&s
    yield 0


def bits(s):
    while s:
        b=s&-s
        yield b
        s-=b


def weight(s,loss):
    forced=sum(loss[b] for b in bits(s))
    return 4*forced if forced else 3*loss[s]


def tables(n,h,k):
    # tab[S] = h(Y minus S) for subsets of k marked vertices.
    tab=[h]
    def gen(s):
        if s==(1<<k):
            # In the only possible rectangle test the four marks are distinct.
            if n==12 and k==4:
                for b in (2,4,8):
                    if all(tab[i|j]==6 for i in (1,b) for j in bits(15^(1|b))):
                        return
            yield tuple(tab)
            return
        m=n-s.bit_count()
        prev=[tab[s^b] for b in bits(s)]
        lo=max(lower[m],max(prev)-1)
        hi=min(m,min(prev))
        # Deleting any pair in the exceptional 14-point case costs zero.
        if any(tab[t]==8 and n-t.bit_count()==14
               for t in (s^i^j for i,j in combinations(bits(s),2))):
            lo=max(lo,8)
        for a in range(lo,hi+1):
            # No two forced points after any prior deletions in these cases.
            if (m+1,a+1) in ((4,3),(13,8),(15,9)):
                if any(tab[s^i]==a+1 and any(tab[(s^i)|j]==a
                           for j in bits(((1<<k)-1)^s) if ((s^i)|j)<s)
                       for i in bits(s)):
                    continue
            tab.append(a)
            yield from gen(s+1)
            tab.pop()
    yield from gen(1)


def interfaces(k,n):
    # Up to permutation the sizes and intersection determine both interfaces.
    for p,q in product(range(3),repeat=2):
        if p>=n or not max(p,q)<=k<=p+q:
            continue
        P=(1<<p)-1
        Q=((1<<q)-1)<<(k-q)
        states={0:[(0,)],1:[(0,0),(0,1)],
                2:[(0,0,0,0),(0,0,0,1),(0,0,1,1),
                   (0,1,0,1),(0,1,1,1),(0,1,1,2)]}
        for loss in states[p]:
            yield P,Q,loss,max(2,weight(P,loss))


def sharp_example():
    # Ma--Tang, Lemma 5.1, arXiv:2602.23282
    A=(0,136,200,243,246,249,272,286,298,323,400,528,596,1056)
    for B in combinations(A,4):
        assert len({y-x for x,y in combinations(B,2)})>=5
    def sidon(S):
        return len({x+y for x,y in combinations_with_replacement(S,2)})==len(S)*(len(S)+1)//2
    assert not any(sidon(S) for S in combinations(A,9))
    best=[set(S) for S in combinations(A,8) if sidon(S)]
    assert best and 9*8-5*len(A)==2
    assert all(any(S.isdisjoint(p) for S in best) for p in combinations(A,2))
    print('Ma-Tang: h=8, D=2, all 91 pairs avoidable')


def run():
    sharp_example()
    total=0
    for n in range(1,21):
        steps=0
        for h in range(lower[n],n+1):
            if 9*h-5*n>=16:
                break  # covered by the large-surplus argument
            for k in range(min(n,4)+1):
                cases=list(interfaces(k,n))
                for t in tables(n,h,k):
                    for P,Q,x,old in cases:
                        # Gains over h(X), including when a shared vertex is deleted.
                        gains={K:max(t[U|K]-x[U]-(P^U).bit_count()
                                     for U in subsets(P) if not K&P&~U)
                               for K in subsets(Q)}
                        y={K:gains[0]-v for K,v in gains.items()}
                        value=old+9*gains[0]-5*(n-P.bit_count())
                        assert value>=max(2,weight(Q,y)),(n,h,P,Q,x,t,y,value)
                        steps+=1
        total+=steps
        print('block',n,'cases',steps)
    print('PASS',total)


if __name__=='__main__':
    run()
