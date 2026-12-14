"""Independent generation of the small cores needed in v22."""
from check757_v22 import unpack,read_file,verify,Q
from itertools import combinations as C, product, permutations
from collections import Counter
import json
def generate(D):
    n=len(D)
    # Sorted triples. Within a degree class, use fresh labels in order.
    d=list(D)
    used=[0]*n
    def visit(F):
        if len(F)*3==sum(D):
            assert not any(d)
            yield F
            return
        a=next(i for i in range(n) if d[i])
        if sum(d[i]>0 and not (used[a]>>i&1) for i in range(a+1,n))<2*d[a]:return
        start=F[-1][1]+1 if F and F[-1][0]==a else a+1
        for b in range(start,n):
            if d[b]==0 or (used[a]>>b)&1:continue
            if b>a+1 and D[b-1]==D[b] and d[b-1]==D[b]:continue
            for c in range(b+1,n):
                if d[c]==0 or ((used[a]|used[b])>>c)&1:continue
                if c>b+1 and D[c-1]==D[c] and d[c-1]==D[c]:continue
                mask=(1<<a)|(1<<b)|(1<<c)
                # Bits on the diagonal are irrelevant. Off the diagonal no bit is reused.
                for i in (a,b,c):d[i]-=1;used[i]^=mask
                yield from visit(F+((a,b,c),))
                for i in (a,b,c):d[i]+=1;used[i]^=mask
    yield from visit(())

def valid(B,heavy):
    for x,y in C(B,2):
        if x&y:continue
        for v in heavy:
            if not(v&(x|y)) and sum(1 for w in B if w&v and w&x and w&y)>=3:return False
    for i in range(5,len(B)):
        for s in C(B,i):
            z=0
            for e in s:z|=e
            if z.bit_count()<i+2:return False
    return True

def mask(s):
    return sum(1<<x for x in s)

def degrees(n,total,low=1):
    if n==0:
        if not total:yield ()
        return
    for i in range(low,6):
        if i*n<=total<=i+5*(n-1):
            for tail in degrees(n-1,total-i,i):yield tail+(i,)



def canonical(F,n):
    # Refine the incident color patterns. For unresolved classes, individualize
    # each member in turn, refine again and take the least complete form.
    links=[[tuple(x for x in e if x!=i) for e in F if i in e] for i in range(n)]
    def search(L):
        while True:
            A=[(L[i],tuple(sorted((min(L[a],L[b]),max(L[a],L[b])) for a,b in links[i])))
               for i in range(n)]
            keys=sorted(set(A))
            R=[keys.index(x) for x in A]
            if len(set(R))==len(set(L)):
                L=R
                break
            L=R
        if len(keys)==n:
            return tuple(sorted(tuple(sorted(L[x] for x in e)) for e in F))
        buckets=[[i for i in range(n) if L[i]==j] for j in range(len(keys))]
        group=min((g for g in buckets if len(g)>=2),key=lambda g:(len(g),L[g[0]]))
        return min(search([len(keys) if j==i else c for j,c in enumerate(L)]) for i in group)
    return search([0]*n)

def words(n,h):
    out=[]
    for k in range(1,h+1):
        for a in C(range(n),k):
            for vals in product([1,2],repeat=k-1):
                if max(vals.count(1)+1,vals.count(2))>n-k:continue
                w=[0]*n
                for j,x in zip(a,(1,)+vals):w[j]=x
                out.append(w)
    return {e:sum(1<<i for i,w in enumerate(out) if sum(w[j] for j in e)%3==0) for e in C(range(n),3)}
def sm(n):
    tab=words(n,4);tab2=words(n,n*2//3)
    keep=set()
    for m in range((n+2)//3,n-1):
        cnt=Counter()
        for D in degrees(n,3*m):
            if D[0]*2>=n:continue
            heavy=[1<<i for i,d in enumerate(D) if d>=3]
            for F in generate(D):
                cnt["raw"]+=1
                s=t=-1
                for e in F:s&=tab[e];t&=tab2[e]
                if s or not t or not valid(list(map(mask,F)),heavy):continue
                cnt["left"]+=1
                keep.add(canonical(F,n))

    return sorted(keep)

def forbid():
    count=0
    for v in product((-2,1,4),repeat=3):
        for j in range(3):
            if v.count(-2)>1 or v[1]==4 or v[j]==1:continue
            den=sum(v)-3*v[j]
            assert den!=0
            x=Q(3*v[j]*(j-1)+v[0]-v[2],den)
            a=(x-1,x,x+1)
            B=[0,*a]+[c*r/2 for c,r in zip(a,v)]
            assert len(set(B))<7 or len({x+y for x,y in C(B,2)})<21
            count+=1
    assert count==18
def run():
    forbid()
    for n,expected in [(8,6),(9,42),(10,383)]:
        K=set(sm(n))
        assert len(K)==expected
        for F,T in read_file('cr'+str(n)+'.json'):
            assert all(len(set(e))==len(e)==3 and min(e)>=0 and max(e)<n for e in F)
            K.remove(canonical(F,n))
            verify([9],n,[],list(map(mask,F)),unpack(T),base=True)
        assert not K
        print('n',n,'all core types',expected,'PASS',flush=True)

if __name__=='__main__':run()
