"""Erdos #757 v39: exact ten-label check for the only remaining local branch.
Standard library, Python >=3.10 without -O. Independent of the four-point script.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
if not __debug__:
    raise RuntimeError("run with assertions")

def normalize(edges, mids):
    # Unused labels are distinct real numbers, normalized to 0 and 1.
    r,s=sorted(set(range(10))-set(mids))
    a=[]
    for edge,mid in zip(edges,mids):
        a.append([Q(3*(i==mid)-(i in edge)) for i in range(10)]+[Q(0)])
    for i,q in [(r,0),(s,1)]:
        a.append([Q(i==j) for j in range(10)]+[Q(q)])
    for j in range(10):
        p=next(k for k in range(j,10) if a[k][j])
        a[p],a[j]=a[j],a[p]
        a[j]=[x/a[j][j] for x in a[j]]
        for i in range(10):
            if i!=j and a[i][j]:
                a[i]=[x-a[i][j]*y for x,y in zip(a[i],a[j])]
    val=tuple(row[10] for row in a)
    assert (val[r],val[s])==(0,1)
    assert all(sum(val[j] for j in e)==3*val[m] for e,m in zip(edges,mids))
    return val

def inner():
    edges=[tuple(map(int,e)) for e in "012 034 135 245 367 389 468 579".split()]
    stats=Counter()
    good=set()
    for mids in product(*edges):
        if len(set(mids))<8:
            continue
        val=normalize(edges,mids)
        if len(set(val))!=10:
            stats['equal points']+=1
            continue
        if len({x+y for x,y in combinations(val,2)})!=45:
            stats['equal sums']+=1
            continue
        for four in combinations(val,4):
            assert len({abs(x-y) for x,y in combinations(four,2)})>=5
        ap={tuple(sorted((i,j,k))) for i,j in combinations(range(10),2)
            for k in range(10) if val[i]+val[j]==2*val[k]}
        assert ap==set(edges)
        assert len({0,1,2}-set(mids))==len({3,4,5}-set(mids))==1
        stats['valid cores']+=1
        good.add(mids)
    a=[(0,3,1,5),(0,4,5,2),(1,0,3,4),(1,4,5,2),(2,0,5,4),(2,4,1,5)]
    b=[(6,9,8,7),(7,8,6,9)]
    assert good=={l+r for l,r in product(a,b)}
    assert stats=={'equal points':92,'equal sums':148,'valid cores':12}
    print("independent rational normalization, all 252 choices nonsingular:",dict(stats))

def budgets():
    assert [i for i in range(1,52) if (4*i-1)%9==0]==[7,16,25,34,43]
    for i in range(1,44):
        h=2 if i==3 else (70*i+50+128)//129
        assert 9*h>=5*i
    g=lambda n,m,t:35*n+24*m-129*t
    assert [g(*r) for r in [(43,41,19),(42,39,18),(40,37,17),(39,35,17)]]==[38,84,95,12]
    assert 95-35-24*3<0
    assert 12+35+2*24==95
    assert all(a+2<4 if a<2 else a+2<6 for a in [0,1,2])
    print("price thresholds and rotated extensions: verified")
def screen():
    stats=Counter()
    ids={1,2,3,4}
    for a in product(range(5),repeat=6):
        if any(row.count(0)>1 or len(set(row)-{0})<3-row.count(0)
               for row in (a[:3],a[3:])): continue
        if any(a[i]==a[i+3]!=0 for i in range(3)):continue
        if 6-a.count(0)>len(set(a)-{0})+1:continue
        c=Counter(a)
        double={i for i in ids if c[i]==2}
        missing=set()
        for p in product((0,1),repeat=3):
            if len(set(p))==1:continue
            take={a[j+3*r] for j,r in enumerate(p)}-{0}
            if double<=take:
                missing.add(tuple(sorted(ids-take)))
        if any(len(s)==1 for s in missing):
            stats[1]+=1
        elif any(len(s)==2 and min(c[i] for i in s)==0 for s in missing):
            stats[2]+=1
        else:
            assert all(c[i]==1 for i in ids)
            assert any(all(tuple(sorted([x,y])) in missing for x in left
                           for y in ids-set(left)) for left in combinations(ids,2))
            stats[3]+=1
    assert stats=={1:1008,2:288,3:72}
    print("two separated single edges, surviving labelings:",dict(stats))
    out=[]
    for n in range(3,40):
        for d in range(4,n):
            for t in range(1,n+1):
                g=59*n-24*d-129*t
                z=7*n-4*d+2-15*t
                w=11*n-5*d+1-24*t
                if 2*(d-2)<=g<=12 and z>=0 and w>0:
                    out.append((n,n-d,t,d,g,w,z))
    assert out==[(28,24,12,4,8,1,2),(35,30,15,5,10,1,2),(39,35,17,4,12,2,4)]
    print("conditional final parameters:",out)

if __name__=='__main__':
    budgets()
    inner()
    screen()
