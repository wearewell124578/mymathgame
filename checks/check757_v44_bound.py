"""Endpoint identities, the general degree argument, and exact finite cases."""
from itertools import combinations, combinations_with_replacement
from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys,json
from finite757_v15 import O, copies, sidon, dynamic, exact_tau
assert __debug__
for n,m,c,t in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]:
    w,z=6*n+5*m+c-24*t,3*n+4*m+2*c-15*t
    T=7*w-3*z
    assert T==33*n+23*m+c-123*t
    assert 123*(n-t)-67*n==23*(n-m)-c+T
    assert 6*T-9*(n-m)+48*c==189*n+147*m+54*c-738*t
    assert 3*n==21*(n-m)-33*c+41*w-8*T
for j in range(4,9):
    for b in range(2*j+1):
        for i in range(2*j-b+1):
            dt=89-23*j+b-33*i
            assert dt<=89-21*j-34*i
            if dt>=0:
                assert j==4 and i==0 and dt<=5
                if b<j:assert (b,dt)==(3,0)
assert 89-21*5<0 and 2+4-1<2*3
assert F(67,123)-F(80,147)==F(1,2009)
assert F(5,9)-F(67,123)==F(4,369)
new=lambda n:(67*n+167+(n!=3))//123
old=lambda n:(80*n+200+(n!=3))//147
gains=[]
for n in range(1,250):
    assert F(67*n+45,123)-F(80*n+54,147)==F(n-3,2009)
    assert new(n)>=old(n)
    if new(n)>old(n):gains.append(n)
assert gains[:6]==[82,93,104,115,126,161]
assert [n for n in range(123) if (67*n+45)%123==0]==[3]
for r in (0,1,2):
    n,t=3+123*r,1+56*r
    m=n-2
    w,z=11*n-9-24*t,7*n-6-15*t
    assert w==9*r and z==21*r and 7*w-3*z==0
    assert 7*w-3*(z-3)==9
    n=14+123*r
    t=6+56*r
    w,z=11*n-9-24*t,7*n-6-15*t
    assert (w,z,7*w-3*z)==(1+9*r,2+21*r,1)
    assert 6*(7*w-3*(z-3))+48-9*5==63
    assert 36-5<=32 and 63-5*7<=32 and 63-5*15<0
assert F(67*82+46,123)>F(80*82+55,147)
print("First gains",gains, "endpoint identities passed")
for n,H,m,S,k in [(82,46,80,O[:-1],8),(93,52,91,(3,5,7),10)]:
    blocks=copies([S]+[O]*k)
    A=sorted(set().union(*blocks))
    assert len(A)==n and new(n)==H and old(n)==H-1
    count=0
    for a,b,c,d in combinations(A,4):
        assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
        count+=1
    assert count==comb(n,4)
    sid=sorted(dynamic(blocks))
    assert H==len(sid)==len(set(sid)) and set(sid)<=set(A) and sidon(sid)
    assert len({a+b for a,b in combinations_with_replacement(sid,2)})==H*(H+1)//2
    assert exact_tau(A)==(n-H,m)
    ap=[(i,j,r) for i,j,r in combinations(range(n),3) if A[i]+A[r]==2*A[j]]
    assert len(ap)==m and all(not {A[i] for i in e}<=set(sid) for e in ap)
    data=dict(A=list(map(str,A)),sidon=list(map(str,sid)),
              sidon_indices_zero_based=[A.index(x) for x in sid],
              AP_indices_zero_based=[list(z) for z in ap])
    file=Path(__file__).with_name('Erdos757_'+str(n)+'.json')
    if '--write' in sys.argv:file.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    assert json.loads(file.read_text(encoding='utf-8'))==data
    print('PASS n',n,'quadruples',count,'edges',m,'exact tau',n-H,'Sidon',H)
