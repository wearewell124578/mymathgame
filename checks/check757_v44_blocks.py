"""Integer checks for draft 44, lower blocks. Read the proof for structural inputs."""
from functools import lru_cache
from itertools import product

D = [(46,42,20),(50,47,22),(54,52,24),(43,36,18),
     (44,40,19),(47,41,20),(50,42,21),(51,46,22)]


def g(n,m,t):
    return 35*n+24*m-129*t


def params(n,m,t):
    return 6*n+5*m+1-24*t, 3*n+4*m+2-15*t


def ok(n,m,t):
    w,z=params(n,m,t)
    if not (3<=n and 1<=m<=n-2 and 1<=t<=m): return False
    if min(w,z,3*w-z)<0 or g(n,m,t)<2*(n-m-2): return False
    if w==0 and n not in (3,10,17): return False
    if w==1 and (n,z)!=(14,2): return False
    if (w,z)==(2,4) and n!=25: return False
    return (n,m,t)!=(43,40,19)


blocks=[(n,m,t) for n in range(3,60) for m in range(1,n-1)
        for t in range(1,m+1) if ok(n,m,t) and g(n,m,t)<=34]


@lru_cache(None)
def split(q,k,first=0):
    n,m,t=q
    assert g(*q)<=34
    if k==1:
        return [(q,)] if ok(*q) and (not first or blocks[first]<=q) else []
    if n<3*k or m<k or n-m<2*k or t<k or g(*q)<0: return []
    ans=[]
    for i in range(first,len(blocks)):
        a,b,c=blocks[i]
        if a>n//k: break
        if g(a,b,c)>g(*q): continue
        for p in split((n-a,m-b,t-c),k-1,i):
            ans.append((blocks[i],)+p)
    return ans


def upto(q,k):
    return sum((split(q,j) for j in range(1,k+1)),[])


def sizes(q,k):
    return {tuple(v[0] for v in p) for p in upto(q,k)}


def main():
    assert {a for a in blocks if g(*a)<=3}=={(3,1,1),(10,7,4)}
    assert {a for a in blocks if g(*a)<=12}=={
        (3,1,1),(10,7,4),(17,13,7),(14,12,6),(25,23,11),(36,34,16)}
    for a in [(54,51,24),(50,46,22),(36,34,16),(47,45,21)]:
        w,z=params(*a)
        assert 8*w-3*z-a[0]+a[1]+7<14
    for a,b,s in [(48,44,21),(55,50,24)]:
        assert params(a,b,s)==(5,7) and not upto((a,b-1,s),3)
        assert sizes((a-2,b-3,s-1),2)<= {(10,36),(3,50),(17,36)}
    vv=[{(10,36)},{(50,),(3,47),(14,36),(25,25)},{(54,)},
        {(43,),(3,40),(10,33),(14,29),(17,26)},
        {(44,),(3,41),(8,36),(10,34),(14,30),(19,25)},
        {(47,),(3,44),(10,37),(14,33),(17,30),(22,25)},
        {(50,),(3,47),(10,40),(14,36),(17,33)},
        {(51,),(3,48),(10,41),(14,37),(15,36),(17,34),(25,26)}]
    gg=[set(),set(),set(),{(10,14,17)},
        {(17,25),(3,3,36),(3,14,25),(14,14,14)},
        {(3,17,25),(10,10,25),(14,14,17)},{(14,17,17)},
        {(3,10,36),(10,14,25)}]
    ylist=[None,(47,45,21),None,(40,34,17),(41,38,18),
           (44,39,19),(47,40,20),(48,44,21)]
    rlist=[(42,37,18),D[0],D[1],(39,31,16),(40,35,17),D[3],(46,37,19),D[5]]

    for i,(n,m,t) in enumerate(D):
        h=g(n,m,t)
        assert h==[38,40,42,47,49,49,49,51][i]
        v=n,m-1,t
        q=n-2,m-4,t-1
        assert g(*v)==h-24 and g(*q)==h-37
        assert sizes(v,2)==vv[i] and sizes(q,3)==gg[i]
        for p in upto(v,3):
            for a in p:
                w,z=params(*a)
                if 18*w-3*z>=66:
                    assert ((w,z)==(5,7) and a[0] in (34,41,48)) or a==(45,43,20),a
        y=n-3,m-2,t-1
        assert (y if ok(*y) else None)==ylist[i]
        assert not ok(n+1,m+2,t+1)
        assert not ok(n-1,m,t) or (n-1,m,t)==(50,46,22)
        gsmall=n-3,m-3,t-1
        assert g(*gsmall)==h-48 and not upto(gsmall,4)
        r=n-4,m-5,t-2
        assert r==rlist[i] and g(*r)==h-2 and not ok(n-5,m-5,t-2)
        print(i+1,'D',D[i],'g',h,'V',sorted(vv[i]),'G',sorted(gg[i]))
        if i<3: continue
        a,b,s=n+4,m+4,t+2
        assert params(a,b,s)==[(3,3),(5,7),(4,5),(3,3),(5,7)][i-3]
        assert g(a,b,s)==h-22 and not upto((a,b-1,s),3)
        assert g(a-3,b-3,s-2)==g(a,b,s)+81
        assert not ok(a-3,b-2,s-1)
        assert not ok(a-5,b-4,s-2) or (a-5,b-4,s-2)==(50,46,22)
        if i==3: continue
        assert not split((a+1,b-2,s),2)
        joins=split((a+3,b+1,s+1),2)
        tight={u[0] for p in joins for u in p if u[0]-u[1]==2}
        assert tight==[{3,14,25,34,36},{3,14,25},{3,14},{3,14,25,36}][i-4],tight
        for p in joins:
            if 34 in [u[0] for u in p]: assert (17,13,7) in p
        print('X',a,b,s,'tight patch',sorted(tight))
    for k in (2,3,4):
        for touches in product(range(1,2**k),repeat=4):
            if any(x.bit_count()>2 for x in touches):continue
            if any(sum(bool(x&(1<<j)) for x in touches)<2 for j in range(k)):continue
            def works(p):
                if not all(x&(1<<j) for x,j in zip(touches,p)):return False
                for j in range(k):
                    if p.count(j)<=1: continue
                    if p.count(j)>2 or k==4:return False
                    if k==3 and j and any(x!=1<<j for x,l in zip(touches,p) if j==l):
                        return False
                return True
            assert any(works(p) for p in product(range(k),repeat=4)),touches
    print('Low blocks and assignments PASS')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions.')
    main()
