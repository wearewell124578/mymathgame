"""Alternative small-block verification. Python 3.10+, next to check757_gluing.py.
Only the canonical relabeling routine is imported from the main verifier.
"""
from collections import Counter
from itertools import combinations as C
from check757_gluing import canon


def stars(d):
    # Max degree at 0. Fix one more edge by the symmetries of the star.
    spoke=tuple((0,2*i+1,2*i+2) for i in range(d))
    candidates=[e for e in C(range(1,10),3)
                if all(len(set(e).intersection(f))<=1 for f in spoke)]
    conflicts={e:{f for f in candidates if len(set(e).intersection(f))>=2}
               for e in candidates}
    deg=[d]+[1]*(2*d)+[0]*(9-2*d)
    def rec(E,left):
        if len(E)>=7 and min(deg):
            yield E
        if len(E)==8:
            return
        for i,e in enumerate(left):
            if any(deg[v]==d for v in e):
                continue
            for v in e:
                deg[v]+=1
            yield from rec(E+(e,),[f for f in left[i+1:] if f not in conflicts[e]])
            for v in e:
                deg[v]-=1
    for a in range(4):
        e=tuple(range(1,2*a+1,2))+tuple(range(2*d+1,2*d+4-a))
        if e in candidates:
            for v in e:
                deg[v]+=1
            yield from rec(spoke+(e,),[f for f in candidates if f not in conflicts[e]])
            for v in e:
                deg[v]-=1


def good(E):
    # Check the union of every subfamily and the degree sequence on 5 edges.
    for k in range(4,len(E)+1):
        for sub in C(E,k):
            cnt=Counter(x for e in sub for x in e)
            if len(cnt)<k+2:
                return False
            # In a linear system the three edges at the degree-3 point
            # partition the other six vertices, leaving two disjoint triples.
            if k==5 and sorted(cnt.values())==[2]*6+[3]:
                return False
    return True


def can_hit(E,t):
    if not E:
        return True
    if t==0:
        return False
    return any(can_hit([e for e in E if v not in e],t-1) for v in E[0])


def bases():
    seen=set()
    for d in (3,4):
        for E in stars(d):
            if can_hit(E,3):
                continue
            H=canon(E,10)
            if H not in seen:
                seen.add(H)
                if good(H):
                    yield H


def add_one(E,n):
    # No distinguished second endpoint. Include all choices of a new star.
    pairs=[p for p in C(range(n),2) if not any(set(p)<=set(e) for e in E)]
    for d in range(1,n-len(E)):
        for P in C(pairs,d):
            if len(set().union(*P))==2*d:
                yield E+tuple((x,y,n) for x,y in P)


def forced(E):
    assert not can_hit(E,3)
    return [i for i in range(11) if not can_hit([e for e in E if i not in e],3)]


def classify():
    seed=list(bases())
    counts=Counter(map(len,seed))
    print('star cores',counts,flush=True)
    assert counts=={7:5,8:73}
    middle=set()
    for E in seed:
        for G in add_one(E,10):
            # Vertex 10 is forced since E has no 3-cover.
            if can_hit(G,4) and len(forced(G))>=2 and good(G):
                middle.add(canon(G,11))
    print('intermediate',len(middle),flush=True)
    bad11=set()
    bad12=set()
    for H in middle:
        F=forced(H)
        if len(H)==9 and len(F)>=3:
            holes=sum(not any(set(p)<=set(e) for e in H) for p in C(F,2))
            if holes>=2:
                bad11.add(H)
        # Drop the new vertex 11 and one vertex of F on one diagonal.
        # For some y in H, dropping y instead of 11 must work for both.
        for J in add_one(H,11):
            for y in range(11):
                count=0
                for v in F:
                    if v==y:
                        continue
                    K=[e for e in J if y not in e and v not in e]
                    if len(K)>=7 and not can_hit(K,3):
                        count+=1
                if count>=2:
                    if good(J):
                        bad12.add(canon(J,12))
                    break
    return bad11,bad12


def valid(E):
    n=len(E)+2
    p=65537
    V=set(range(n))
    def rec(i,cens):
        if i<len(E):
            for u in E[i]:
                if u not in cens:yield from rec(i+1,cens+[u])
            return
        a,b=sorted(V-set(cens))
        m=n-2
        mat=[[(-2 if k==u else 1 if k in e else 0) for k in cens]+[-int(b in e)] for e,u in zip(E,cens)]
        for j in range(m):
            h=next((x for x in range(j,m) if mat[x][j]),None)
            if h is None:return
            mat[h],mat[j]=mat[j],mat[h]
            r=mat[j]
            inv=pow(r[j],-1,p)
            for h in range(j+1,m):
                c=mat[h][j]
                if c:
                    k=(c*inv)%p
                    row=mat[h]
                    for l in range(j+1,m+1):row[l]=(row[l]-k*r[l])%p
        X=[0]*n;X[b]=1
        seen={0,1}
        for j in reversed(range(m)):
            r=mat[j]
            v=(r[m]-sum(r[l]*X[cens[l]] for l in range(j+1,m)))*pow(r[j],-1,p)%p
            if v in seen:return
            X[cens[j]]=v;seen.add(v)
        if len({(a+b)%p for a,b in C(X,2)})==n*(n-1)//2:
            yield cens
    return rec(0,[])


def run():
    # Hadamard bounds the original and Cramer determinants by 6**5.
    # Thus even a difference of two pair sums has numerator < 65537.
    assert 4*6**5<65537
    for n,group,num in zip((11,12),classify(),(1,2)):
        print('size',n,'candidates',len(group))
        assert len(group)==num
        for E in sorted(group):
            assert len(E)==n-2
            assert next(valid(E),None) is None
            print('  excluded mod 65537',E)
    print('PASS')


if __name__=='__main__':
    run()
