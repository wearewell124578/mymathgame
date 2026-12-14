"""Erdos #757, draft 21. Complete local classification, Python 3.10+.
All masks in this program use one bit per vertex unless stated otherwise.
No input data or third-party packages needed.
"""
from itertools import combinations as C, permutations, product
from collections import Counter
from fractions import Fraction
from ring757_v21 import E, profile, formula
if not __debug__:
    raise SystemExit("Please enable assertions.")

def forbidden():
    count=0
    for r in product((-2,1,4),repeat=3):
        for j in range(3):
            if r.count(-2)>1 or r[1]==4 or r[j]==1:continue
            den=sum(r)-3*r[j]
            assert den
            count+=1
            x=Fraction(3*r[j]*(j-1)+r[0]-r[2],den)
            a=[x+i-1 for i in range(3)]
            b=[a[i]*r[i]/2 for i in range(3)]
            u=[0]+a+b
            assert len(set(u))<7 or len({v+w for v,w in C(u,2)})<21
    print("F7 cases",count)

def generate(D):
    # Sorted triples. Within a degree class, use fresh labels in order.
    d=list(D)
    used=[0]*11
    def visit(F):
        if len(F)==9:
            assert not any(d)
            yield F
            return
        a=next(i for i in range(11) if d[i])
        if sum(d[i]>0 and not (used[a]>>i&1) for i in range(a+1,11))<2*d[a]:return
        start=F[-1][1]+1 if F and F[-1][0]==a else a+1
        for b in range(start,11):
            if d[b]==0 or (used[a]>>b)&1:continue
            if b>a+1 and D[b-1]==D[b] and d[b-1]==D[b]:continue
            for c in range(b+1,11):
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
    for i in range(5,9):
        for s in C(B,i):
            z=0
            for e in s:z|=e
            if z.bit_count()<i+2:return False
    return True

def mask(s):
    return sum(1<<x for x in s)

def hit_table(k):
    # In hit[e], bit j corresponds to the j-th k-set; 1 means that it hits e.
    sets=[mask(s) for s in C(range(11),k)]
    hit={m:mask(i for i,a in enumerate(sets) if a&m)
         for m in (mask(s) for s in C(range(11),3))}
    use=[mask(i for i,a in enumerate(sets) if a>>v&1) for v in range(11)]
    return hit,use

def covers(B,hit):
    w=hit[B[0]]
    for e in B[1:]:w&=hit[e]
    return w

def orbit(G,D):
    groups=[[i for i,d in enumerate(D) if d==a] for a in sorted(set(D),reverse=True)]
    for parts in product(*(permutations(g) for g in groups)):
        p=list(range(11))
        for g,part in zip(groups,parts):
            for i,j in zip(g,part):p[i]=j
        yield frozenset(mask(p[i] for i in e) for e in G)

def degrees(n,total,low=1):
    if n==0:
        if not total:yield ()
        return
    for i in range(low,6):
        if i*n<=total<=i+5*(n-1):
            for tail in degrees(n-1,total-i,i):yield tail+(i,)

from math import lcm
def realize(E,n,count):
    def rec(i,used,mat):
        if i<len(E):
            for v in E[i]:
                if v not in used:
                    row=[(2 if j==v else -int(j in E[i])) for j in range(n)]
                    yield from rec(i+1,used|{v},mat+[row])
            return
        a,b=sorted(set(range(n))-used)
        count['distinct']+=1
        M=[[Fraction(r[u]) for u in sorted(used)]+[Fraction(-r[b])] for r in mat]
        k=n-2
        for j in range(k):
            h=next((h for h in range(j,k) if M[h][j]),None)
            if h==None:
                raise AssertionError('unexpected singular matrix')
            M[j],M[h]=M[h],M[j]
            M[j]=[x/M[j][j] for x in M[j]]
            for h in range(k):
                if h!=j and M[h][j]:
                    M[h]=[x-M[h][j]*y for x,y in zip(M[h],M[j])]
        sol={a:Fraction(0),b:Fraction(1)}
        sol.update({u:r[-1] for u,r in zip(sorted(used),M)})
        X=[sol[i] for i in range(n)]
        if len(set(X))!=n:return
        count['injective']+=1
        if len({x+y for x,y in C(X,2)})!=n*(n-1)//2:return
        D=lcm(*(x.denominator for x in X))
        count['valid']+=1
        yield tuple(int(x*D) for x in X)
    yield from rec(0,set(),[])


def check_links(F,D,marked,out):
    I=sorted(marked)
    assert len(I)==2 and len(out)==1
    O=list(out[0])
    assert [D[i] for i in I+O]==[1,1,2,2]

    order=I+O+sorted(set(range(11))-set(I+O))
    remap=[tuple(order.index(x) for x in e) for e in F]
    a=profile(11,remap)
    assert all(a[z]>=formula(z) for z in range(16))
    assert min(a)==4
    return I,O

def partitions(S):
    if not S:
        yield ()
        return
    u=S[0]
    for p in partitions(S[1:]):yield ((u,),)+p
    for i in range(1,len(S)):
        for p in partitions(S[1:i]+S[i+1:]):yield ((u,S[i]),)+p

def stronger(U,A,F):
    for p in partitions(U):
        if any((A[i]&mask(U))&~mask(e) for e in p for i in e):continue
        # Try one representative from three different groups with total cost 5.
        if any(all(set(e)&set(X) for e in F) for g in C(p,3) for x in product(*g)
               for Y in C(set(range(11))-set(x),2) for X in [x+Y]): continue
        return p

def check_usable(cv,use,marked,F):
    # All but four usable labels are grouped into pairs and singletons.
    # Look for two groups hit at cost 4 or three hit at cost 5.
    L=[i for i in range(11) if i not in marked]
    size=len(L)-4
    A={i:sum(1<<j for j in L if i!=j and cv&use[i]&use[j]) for i in L}
    # Any counterexample can only contain vertices of initial degree <= 5.
    candidates=[i for i in L if A[i].bit_count()<=5]
    for U in C(candidates,size):
        z=mask(U)
        if any((z&A[i]).bit_count()>=2 for i in U):continue
        assert stronger(U,A,F) is None

def main():
    forbidden()
    hit4,use=hit_table(4)
    hit5,use5=hit_table(5)
    smallD=(1,1,2,2)+(3,)*7
    small=[set(orbit(H,smallD)) for H in E]
    assert all(len(s)==20160 for s in small) and small[0].isdisjoint(small[1])
    print('two full orbits, 20160 labelings each')
    stats={i:Counter() for i in (3,4,5)}
    seen={}
    reps=Counter()
    for seq in degrees(11,27):
        D=seq[::-1] if seq[0]==3 else seq
        num=stats[max(D)]
        heavy=[1<<i for i,d in enumerate(D) if d>=3]
        for F in generate(D):
            num['total']+=1
            B=tuple(map(mask,F))
            if not valid(B,heavy):continue
            num['valid']+=1
            cv=covers(B,hit4)
            assert cv
            marked=[i for i,w in enumerate(use) if not w&cv]
            num['marked'+str(len(marked))]+=1
            if len(marked)<=2:check_usable(cv,use,marked,F)
            if len(marked)<2:continue
            out=[]
            if len(marked)==2:
                a,b=marked
                cv5=covers(B,hit5)
                assert cv5&use5[a]&use5[b]
                for x,y in C([i for i in range(11) if i not in marked],2):
                    if cv&use[x]&use[y]:continue
                    if cv5&use5[x]&use5[y]&(use5[a]|use5[b]):continue
                    out.append((x,y))
                if not out:continue
            key=frozenset(B)
            if max(D)==3:
                assert D==smallD
                j=next(i for i,A in enumerate(small) if key in A)
                check_links(F,D,marked,out)
                num['H'+str(j)]+=1
                continue
            # Only these possible exceptions or additional chain blocks require coordinates.
            if key not in seen:
                count=Counter()
                X=next(realize(F,11,count),None)
                this=set(orbit(F,D))
                assert this.isdisjoint(seen)
                if X is None:
                    reps['excluded']+=1
                    print('excluded',F,'assignments',dict(count),flush=True)
                else:
                    reps['extra']+=1
                    I,O=check_links(F,D,marked,out)
                    assert max(D)==4
                    assert {tuple(sorted((x,y,z))) for x,y in C(range(11),2) for z in range(11)
                            if X[x]+X[y]==2*X[z]}==set(F)
                    print('B'+str(reps['extra']+1),X,'I',I,'O',O,flush=True)
                for K in this:seen[K]=X is not None
            if seen[key]:
                check_links(F,D,marked,out)
                num['extra']+=1
            else:num['excluded']+=1
    for k,v in stats.items():print('Delta',k,dict(sorted(v.items())))
    print('orbits beyond Delta 3',dict(reps))
    assert reps=={'extra':13,'excluded':3}
    assert stats[3]['H0'] and stats[3]['H1']
    print('classification v21 PASS')
if __name__=='__main__':main()
