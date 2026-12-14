"""Draft 42. Small integer profiles and changes in the 40-vertex lemma."""
from itertools import product


def g(n,m,t):
    return 35*n+24*m-129*t


def allowed(n,d,t):
    w=11*n-5*d+1-24*t
    z=7*n-4*d+2-15*t
    if min(w,z,4*w-z)<0 or g(n,n-d,t)<2*(d-2): return False
    if w==0 and n not in (3,10,17): return False
    if w==1 and (n,z)!=(14,2): return False
    if (w,z)==(2,4) and n!=25: return False
    return w,z


def parts(n,m,t):
    table=[(q,q-d,a,*allowed(q,d,a)) for q in range(3,n+1)
           for d in range(2,min(q-1,n-m)+1) for a in range(1,min(t,q)+1)
           if allowed(q,d,a) and g(q,q-d,a)<=g(n,m,t)]
    def split(n,m,t,start,out):
        if n==m==t==0: yield out
        if min(n,m,t)<0 or n<m or g(n,m,t)<0:return
        for i in range(start,len(table)):
            a,b,c,w,z=table[i]
            if a>n:break
            yield from split(n-a,m-b,t-c,i,out+(table[i],))
    return list(split(n,m,t,0,()))


def main():
    data=parts(36,29,15)
    assert len(data)==11
    assert {tuple(y[0] for y in x) for x in data}=={
        (36,),(3,33),(10,26),(14,22),(17,19),
        (3,3,30),(3,8,25),(3,10,23),(3,14,19),(8,14,14),(10,12,14)}
    for x in data:
        assert sum(18*w-3*z for _,_,_,w,z in x)==33+12*(len(x)-1)
        assert max(12*w-3*z+6 for _,_,_,w,z in x)<=39
        print(x)
    assert {tuple(y[0] for y in x) for x in parts(27,20,11)}=={(10,17),(3,10,14)}
    assert [tuple(y[0] for y in x) for x in parts(34,26,14) if len(x)<=2]==[(17,17)]
    assert g(40,34,17)==23 and g(37,31,15)==104 and g(36,30,15)==45
    assert g(35,28,14)==91 and g(33,28,14)==21 and g(36,29,15)==21
    assert g(33,27,14)==-3 and allowed(32,7,13)==(6,3)
    # With two components both touching >=2 pairs, split four pairs 2+2.
    for s in product([1,2,3],repeat=4):
        if min(sum(bool(t&i) for t in s) for i in (1,2))>=2:
            assert any(sum(p)==2 and all(a&(1<<b) for a,b in zip(s,p))
                       for p in product([0,1],repeat=4))
    print('40-point profiles and assignments PASS')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions.')
    main()
