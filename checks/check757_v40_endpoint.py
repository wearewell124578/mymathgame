"""Exact arithmetic for §§9.1–11. No proof of the graph induction."""
import json,sys
from pathlib import Path
from math import comb
from itertools import combinations
from fractions import Fraction as F
from finite757_v15 import copies, dynamic, exact_tau, sidon, O
assert __debug__
for j in range(4,7):
    for b in range(2*j+1):
        for i in range(2*j-b+1):
            delta=208-58*j-75*i+8*b
            assert delta<=208-42*j-83*i
            if delta>=-1:
                assert j==4 and i==0 and 1+delta+4*b<=73
                if b<j:
                    assert (j,b,delta)==(4,3,0) and -6-5*j+b-1+24==0
assert 208-42*5<-1
assert F(158,291)-F(197,363)==F(3,11737)
assert F(5,9)-F(158,291)==F(11,873)
arr=[]; first=[]
for n in range(1,273):
    assert F(158*n+110,291)-F(19*n+14,35)==F(n-224,10185)
    lo=(158*n+400)//291
    assert lo>=(19*n+48)//35
    if lo>(197*n+502)//363:arr.append(n)
    if lo>(19*n+48)//35:first.append(n)
assert arr==[108,143,178,213,248,259,272] and first==[259]
assert 158*108+110==59*291+5 and 291*8-158*14==116
print("First strict gains over draft 39",arr)
def legal(V):
    assert sorted(set(V))==list(V)
    count=0
    for a,b,c,d in combinations(V,4):
        assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
        count+=1
    assert count==comb(len(V),4)
    return count
M=(0,136,200,243,246,249,272,286,298,323,400,528,596,1056)
assert legal(M)==1001 and exact_tau(M)[0]==6
assert len(dynamic([M]))==8 and 35*8-19*14==14
print("N=14 h=8. All 16384 subsets considered, tau=6.")
T=copies([O[2:]]+[O]*11)
V=sorted(set().union(*T))
assert len(V)==108 and legal(V)==5359095
B=sorted(dynamic(T))
assert len(B)==len(set(B))==61 and set(B)<=set(V) and sidon(B)
print("N=108, checked 5359095 quadruples, DP upper=61, Sidon witness=61")
data={"scale":str(269**11),"A":list(map(str,V)),"Sidon":list(map(str,B)),
      "indices_zero_based":[V.index(x) for x in B]}
file=Path(__file__).resolve().with_name('Erdos757_108.json')
if '--write' in sys.argv:
    file.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
assert json.loads(file.read_text(encoding='utf-8'))==data
print("Exact coordinates and witness PASS")
