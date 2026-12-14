"""New two-component and triangle checks, Draft 42. Standard library."""
from itertools import combinations,product
from collections import Counter
def subsets(seq):
    for n in range(len(seq)+1):
        yield from map(frozenset, combinations(seq,n))
def minimum(E,V,S=()):
    return min(len(T) for T in subsets(V) if all((T|set(S))&set(e) for e in E))
assert __debug__
core=['abc','uax','uby','vcz','vdf','zxd','zyf']
assert minimum(core,'abcuvzxyfd')==4
for S in subsets('xydf'):
    cap=minimum(core,'uabcvz',S)
    need=minimum(['rxd','syf'],'rs',S)
    assert cap<=2+need and cap<=max(2,4-len(S))
for S in subsets('xyc'):
    assert minimum(core[:3],'uab',S)<=2-bool(S)
print("All 16 boundary subsets of 7-edge core and 8 of triangle passed")
def partitions(n,block=()):
    if len(block)==n:yield block;return
    for a in range(max(block,default=-1)+2):
        yield from partitions(n,block+(a,))
def checks():
    cnt=Counter()
    for sizes in product(range(3),repeat=4):
        k=sum(sizes)
        if k<3 or k>5:continue
        for slots in partitions(k):
            if len(set(slots))<3:continue
            x=iter(slots)
            P=[tuple(next(x) for _ in range(s)) for s in sizes]
            if any(len(set(p))!=len(p) for p in P):continue
            if any(set(P[j])&set(P[j+1]) for j in [0,2]):continue
            occ=Counter(slots)
            def works(bad):
                for i,j in combinations(range(4),2):
                    if any(len(P[t])==2 for t in range(4) if t not in (i,j)):continue
                    if any(a==b or frozenset((a,b)) not in bad for a in P[i] for b in P[j]):
                        return True
                return False
            assert works(set())
            if len(occ)==3 and max(sizes)==1:
                bad={frozenset(ab) for ab in combinations(occ,2)}
                if not works(bad):
                    assert sorted(sizes)==[0,1,1,1]
                    cnt['triangle']+=1
                else:cnt['single_free']+=1
            for t in occ:
                for ns in subsets(sorted(set(occ)-{t})):
                    if len(ns)>2:continue
                    if any(len(p)==2 and set(p)<=ns|{t} for p in P):
                        if occ[t]!=2 or len(occ)<4:continue
                    bad={frozenset((t,a)) for a in ns}
                    assert works(bad),(P,t,ns)
                    cnt['other']+=1
    assert cnt['triangle']==4
    print('Assignments',cnt)
checks()
assert 16-33+2*9+1==2
assert 16+92+9==117<2*68 and 117-156+27+2<0
assert 16+135+33+9-171==22
assert 16-90-99+171+5==3
assert 16-135-99+342+3==127
assert 127-90-33+1<6 and 127-45-66+1<21
assert 16-135-66+171+6<0 and 16-180-165+342+4==17
assert 16-135-66+171+5<0 and 16-180-132+342+2==48
assert 126-360-330+684+5==125<135
print("Middle arithmetic PASS")
