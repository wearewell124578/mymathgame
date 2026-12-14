"""Exact arithmetic for the end of the global proof and the 119-point example."""
import sys, json
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from math import comb
from finite757_v15 import copies, dynamic, sidon, O
assert __debug__
for j in range(4,8):
    for b in range(2*j+1):
        for i in range(2*j-b+1):
            t=58-16*j+2*b-21*i
            assert t<=58-12*j-23*i
            if t>=0:
                assert j==4 and i==0 and 3*t+6*b<=78
                if b<j:
                    assert (j,b,t)==(4,3,0) and -6-5*j+b-1+24==0
                    assert 2+4-1<2*b
assert 58-12*5<0
assert F(44,81)-F(158,291)==F(2,7857)
assert F(5,9)-F(44,81)==F(1,81)
gain=[]
for n in range(1,236):
    assert F(44*n+30,81)-F(158*n+110,291)==F(2*(n-30),7857)
    lo=(44*n+110)//81
    prev=(158*n+400)//291
    assert lo>=prev or n==3
    if lo>prev:gain.append(n)
assert gain==[119,154,189,200,224,235]
assert 44*119+30==65*81+1 and 158*119+110==65*291-3
assert 44*84+30==46*81 and 81*8-44*14==32
for n,m,c,t in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]:
    w=6*n+5*m+c-24*t
    z=3*n+4*m+2*c-15*t
    T=4*w-z
    assert T==21*n+16*m+2*c-81*t
    assert n==7*(n-m)-11*c+27*w-8*T
    assert 81*(n-t)-44*n==16*(n-m)-2*c+T
print("Endpoint, identities and first gains",gain)
blocks=copies([O]*13)
V=sorted(set().union(*blocks))
assert len(V)==119
B=sorted(dynamic(blocks))
assert len(B)==len(set(B))==67 and set(B)<=set(V) and sidon(B)
pairs={a+b for a,b in combinations(V,2)}
assert len(pairs)==comb(119,2)
edges=[{a,b,(a+b)//2} for a,b in combinations(V,2) if (a+b)%2==0 and (a+b)//2 in set(V)]
assert all(len(e & f)<=1 for e,f in combinations(edges,2))
assert len(edges)==117
count=0
for a,b,c,d in combinations(V,4):
    assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
    count+=1
assert count==comb(119,4)
print("n=119, AP edges",len(edges),"quadruples",count,"DP upper=67, witness=67")
data={"scale":str(269**12),"A":list(map(str,V)),"Sidon":list(map(str,B)),
      "indices_zero_based":[V.index(x) for x in B]}
file=Path(__file__).resolve().with_name('Erdos757_119.json')
if '--write' in sys.argv:
    file.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
assert json.loads(file.read_text(encoding='utf-8'))==data
print("Exact coordinates and witness PASS")
