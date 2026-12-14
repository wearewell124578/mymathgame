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
    T=3*w-z
    assert T==15*n+11*m+c-57*t
    assert n==7*(n-m)-11*c+19*w-8*T
    assert 57*(n-t)-31*n==11*(n-m)-c+T
for j in range(4,9):
    for b in range(2*j+1):
        for i in range(2*j-b+1):
            dt=41-11*j+b-15*i
            assert dt<=41-9*j-16*i
            if dt>=0:
                assert j==4 and i==0 and 3*dt+6*b<=63<68
                if b<j:assert (b,dt)==(3,0)
assert 41-9*5<0 and 2+4-1<2*3
assert F(31,57)-F(44,81)==F(1,1539)
assert F(5,9)-F(31,57)==F(2,171)
new=lambda n:(31*n+77)//57
old=lambda n:(44*n+110)//81
gains=[]
for n in range(1,131):
    assert F(31*n+21,57)-F(44*n+30,81)==F(n-3,1539)
    assert new(n)>=old(n)
    if new(n)>old(n):gains.append(n)
assert gains==[49,84,95,106,130]
assert next(n for n in range(1,131) if 9*new(n)<5*n)==47
print("First gains",gains, "endpoint identities passed")

for n,H,m,S,k in [(49,28,46,(1,2,5),5),(84,47,82,(3,5,7),9)]:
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
