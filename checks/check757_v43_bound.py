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
    T=8*w-3*z
    assert T==39*n+28*m+2*c-147*t
    assert 147*(n-t)-80*n==28*(n-m)-2*c+T
    assert T-(n-m)+7*c==38*n+29*m+9*c-147*t
    assert 3*n==21*(n-m)-33*c+49*w-8*T
for j in range(4,9):
    for b in range(2*j+1):
        for i in range(2*j-b+1):
            dt=106-28*j+2*b-39*i
            assert dt<=106-24*j-41*i
            if dt>=-1:
                assert j==4 and i==0 and dt<=10
                if b<j:assert (b,dt)==(3,0)
assert 106-24*5<-1 and 2+4-1<2*3
assert F(80,147)-F(31,57)==F(1,2793)
assert F(5,9)-F(80,147)==F(5,441)
new=lambda n:(80*n+200+(n!=3))//147
old=lambda n:(31*n+77)//57
gains=[]
for n in range(1,221):
    assert F(80*n+54,147)-F(31*n+21,57)==F(n-3,2793)
    assert new(n)>=old(n)
    if new(n)>old(n):gains.append(n)
assert gains==[60,71,117,128,139,150,174,185,196,207,218]
assert next(n for n in range(1,221) if 9*new(n)<5*n)==47
assert next(n for n in range(48,221) if 9*new(n)<5*n)==56
assert [n for n in range(147) if (80*n+55)%147==0]==[82]
for r in (0,1):
    n,t=82+147*r,37+67*r
    m=n-2
    w,z=11*n-9-24*t,7*n-6-15*t
    assert w==5+9*r and z==13+24*r and 8*w-3*z==1
    assert 8*w-3*(z-3)+7-5==12
print("First gains",gains, "endpoint identities passed")

for n,H,m,S,k in [(60,34,56,(0,1,3,4,5,7),6),(71,40,68,(1,2,3,4,5,6,7,8),7)]:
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
