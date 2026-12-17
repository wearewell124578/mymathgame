from itertools import combinations
B=(0,49,75,83,98,101,117,119,121,159,269)
def sid(C):
 return len({x+y for i,x in enumerate(C) for y in C[i:]})==len(C)*(len(C)+1)//2
def states(V):
 options={}
 for bits in range(1<<len(V)):
  C=tuple(x for i,x in enumerate(V) if bits>>i&1)
  if not sid(C):continue
  key=(tuple(x in C for x in (0,269)),tuple(x in C for x in (101,119)))
  if key not in options or len(C)>len(options[key]):options[key]=C
 return options
T=states(B)
def layers(k,P):
 L=[];d=0
 for j in range(k+1):
  p=18**j*269**(k-j)
  L.append(tuple(d+p*x for x in (P if j==0 else B)))
  d+=101*p
 return L
def optimal(k,P):
 dp={}
 for (_,r),C in states(P).items():
  if r not in dp or len(C)>len(dp[r][0]):dp[r]=[C]
 for j in range(k):
  ds={};new={}
  for (l,r),C in T.items():
   if l not in dp:continue
   M=dp[l]+[C]
   t=sum(map(len,M))-sum((101 in c)+(119 in c) for c in M[:-1])
   if ds.get(r,0)<t:ds[r]=t;new[r]=M
  dp=new
 R=max(ds,key=ds.get)
 M=dp[R]; L=layers(k,P)
 C=sorted({L[j][i] for j,c in enumerate(M) for i,x in enumerate(B if j else P) if x in c})
 return ds[R],C

import json,sys
from pathlib import Path
from math import comb
def check(A):
 s={}; E=set()
 for i,x in enumerate(A):
  for j in range(i,len(A)):
   v=x+A[j]
   if v in s:
    e=frozenset((i,j,*s[v]))
    assert len(e)==3,'two disjoint pairs have the same sum'
    E.add(e)
   else:s[v]=(i,j)
 assert all(len(a&b)<=1 for a,b in combinations(E,2))
 return E
def independent(n,E):
 # Maximise number selected minus a penalty strictly larger than n
 # for every progression fully selected. Eliminate a minimum-width variable.
 L=[((i,),{(0,):0,(1,):1}) for i in range(n)]
 from itertools import product
 for e in E:
  L.append((tuple(sorted(e)),{b:-(n+1)*int(all(b)) for b in product(range(2),repeat=3)}))
 m=0
 for j in range(n):
  support={}
  for S,_ in L:
   for i in S:support.setdefault(i,set()).update(S)
  x=min(support,key=lambda i:(len(support[i]),i))
  S=tuple(sorted(support[x]-{x}));m=max(m,len(S))
  U=[(tuple((S+(x,)).index(i) for i in T),v) for T,v in L if x in T]
  L=[(T,v) for T,v in L if x not in T]
  cost=lambda b:sum(v[tuple(b[i] for i in idx)] for idx,v in U)
  L.append((S,{b:max(cost(b+(0,)),cost(b+(1,))) for b in product(range(2),repeat=len(S))}))
 return sum(v[()] for _,v in L),m
def prove(n,P):
 k=(n-len(P))//9
 L=layers(k,P)
 A=sorted(set().union(*L))
 assert len(A)==n
 for j in range(1,len(L)):
  assert set().union(*L[:j])&set(L[j])=={L[j][0],L[j][-1]}
 h,C=optimal(k,P)
 assert len(C)==h and sid(C)
 E=check(A)
 M,w=independent(n,E)
 assert M==h
 if '--brute' in sys.argv:
  for a,b,c,d in combinations(A,4):
   assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
 print(n,'layers',k+1,'quadruples',comb(n,4),'APs',len(E),'h',h,'width',w,flush=True)
 return dict(N=n,k=k,prefix=P,points=A,h=h,sidon_indices=[A.index(x) for x in C],
             progressions=sorted(sorted(e) for e in E))
prefixes={
 56:(101,119),76:(0,83,101,119),96:(0,49,83,98,101,119),
 116:(49,75,83,98,101,117,119,121),136:B[:-1],156:(83,101,119)}
if __name__=='__main__':
 data=[prove(n,P) for n,P in prefixes.items()]
 assert all(o['h']==(11*o['N']+24)//20 for o in data)
 path=Path(__file__).with_name('witness59.json')
 if '--write' in sys.argv:
  path.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
 else:
  assert json.loads(path.read_text(encoding='utf8'))==json.loads(json.dumps(data))
