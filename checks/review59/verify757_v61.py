"""Exact arithmetic and local finite checks for Draft 61.
Requires only Python 3.10+. Does not solve the complete finite problem R."""
from fractions import Fraction as Q
from itertools import product, permutations,combinations
from collections import Counter
F=frozenset(frozenset(map(int,s)) for s in '012 034 056 135 246'.split())
def vert(H):return frozenset().union(*H)
def deg(H):return Counter(v for e in H for v in e)
def lin(H):return all(len(e&f)<2 for e,f in combinations(H,2))
def trans(H,d):return frozenset(frozenset(d[v] for v in e) for e in H)
def overlap(H,sz=1):
 out=set()
 dh=deg(H)
 V=vert(H)
 for n in range(sz,6):
  for S in combinations(F,n):
   W=vert(S)
   for target in combinations(H,n):
    if len(vert(target))!=len(W):continue
    # total degree bound on shared vertices
    if sum(dh[i] for i in vert(target))+sum(deg(F)[i] for i in W)-3*n>3*len(W):continue
    def rec(i,d):
     if i==n:
      for k,w in enumerate(vert(F)-W):d[w]=len(V)+k
      G=trans(F,d)
      if G&H==set(T) and max(deg(G|H).values())<=3 and lin(G|H):
       out.add(G)
      return
     for p in permutations(S[i]):
      m=dict(zip(p,T[i]))
      if any(v in d and d[v]!=t for v,t in m.items()):continue
      q=d|m
      if len(set(q.values()))==len(q):rec(i+1,q)
    for T in permutations(target):
     rec(0,{})
 return out
def show(H):return sorted(tuple(sorted(e)) for e in H)

def canonical(G,H):
 # New labels are immaterial, old ones must remain fixed.
 V=vert(H); fresh=sorted(vert(G)-V); num=len(V)
 assert V==set(range(num))
 def pull(p):
  d=dict(zip(fresh,p))
  return tuple(sorted(tuple(sorted(d.get(v,v) for v in e)) for e in G))
 return min(pull(p) for p in permutations(range(num,num+len(fresh))))
def direct_overlap(H):
 # Independent of the edge maps above. A linear 5-edge triple
 # system with degrees 3,2^6 is F. Its 3-spoke star uses all 7
 # vertices and the remaining two edges are disjoint transversals.
 V=vert(H); dh=deg(H); P={tuple(sorted(q)) for e in H for q in combinations(e,2)}
 R=set()
 for n in range(1,6):
  for S in combinations(H,n):
   U=vert(S); ds=deg(S)
   if len(U)>7 or any(dh[x]-ds[x]>1 for x in U):continue
   W=sorted(U)+list(range(len(V),len(V)+7-len(U)))
   poss=[frozenset(e) for e in combinations(W,3) if
         all(dh[x]<3 for x in e) and not P.intersection(combinations(e,2))]
   for B in combinations(poss,5-n):
    G=frozenset(S+B)
    if sorted(deg(G).values())!=[2]*6+[3]:continue
    if max(deg(H|G).values())<=3 and lin(G):R.add(canonical(G,H))
 return R

def local():
 cases=Counter()
 results=Counter()
 def crosscheck(H):
  raw=overlap(H)
  r={canonical(G,H) for G in raw}
  assert r==direct_overlap(H)
  return {frozenset(map(frozenset,g)) for g in r}
 for G in crosscheck(F)-{F}:
  core=vert(F)&vert(G)
  H=F|G
  n=len(F&G)
  cases[n]+=1
  T=[J for J in crosscheck(H) if J not in [F,G] and J&F and J&G]
  live=[]
  for J in T:
   B=H|J
   if set(deg(B).values())=={3}:
    assert len(vert(B)) in (8,12)
   else:
    live.append(J)
  remain=set(core).intersection(*(vert(J) for J in live))
  assert remain
  results[n,len(vert(H)),len(H),len(T),len(live),len(remain)]+=1
 assert cases=={1:2,2:2,3:12}
 print("F pairs, up to relabelling only the new vertices",dict(cases))
 print("shared edges, union order/size, all thirds, unsaturated thirds, surviving shared points")
 for k,t in sorted(results.items()):print(k,"multiplicity",t)
 for p,q in combinations(range(7),2):
  assert any(all(e&{p,q,r} for e in F) for r in range(7))
def normal():
 out=set()
 for A in combinations(range(7),3):
  if A!=(0,1,2):continue
  for B in combinations(range(7),3):
   if len(set(A)&set(B))>1:continue
   for C in combinations(range(7),3):
    if max(len(set(C)&set(B)),len(set(C)&set(A)))>1:continue
    mask=tuple(sorted(sum(1<<j for j,L in enumerate((A,B,C)) if i in L) for i in range(7)))
    out.add(mask)
 return sorted(out)
def weak(mask):
 for left in product(*(range(4-i.bit_count()) for i in mask)):
  if sum(left)!=6:continue
  right=tuple(3-i.bit_count()-a for i,a in zip(mask,left))
  if max(left+right)>2:continue
  for i in range(3):
   cols=[j for j,t in enumerate(mask) if not (t>>i&1)]
   assert len(cols)==4
   if any(all(left[j] if j in pair else right[j] for j in cols) for pair in combinations(cols,2)):break
  else:yield left,right

def weights():
 l=Q("5.075")
 u=Q("0.05")
 for n,m,t,r,k in product([7,18],[5,10],[3,9],[1,4],[0,1]):
  Z=20*t-5*n-4*m-2*r
  G=(720+3*u)*t-168*n-(156+u)*m-(72+u)*k
  assert G==Q('36.0075')*Z+Q('12.0375')*(n-m)+Q('0.0175')*m-Q('0.035')*r+Q('72.05')*(r-k)
 for j in [1,2]:
  n={1:2046,2:1729}[j]
  low=Q('36.0075')*3+Q('12.0375')*(2*j)+Q('0.0175')*(n+8*j)-Q('0.035')*(2-j)
  assert low>max(168,Q('128.5')+Q('14.55')*2*j)
 assert Q('36.0075')*3+Q('0.0175')*4115-Q('0.07')-84+Q('72.05')>168
 assert 168-6*l+Q("140.82")>252
 assert max(range(17,4115,20))==4097
 assert max(range(17,2046,20))==2037 and max(range(17,1729,20))==1717
 assert (Q("0.0175")-Q("36.0075")*Q("1e-16"))*350>2*(15-Q("12.0375"))+Q("0.0175")+Q("0.035")+Q("36.0075")*Q("1e-6")
 for n in range(17,4098,20):
  assert (9*n+7)%20==0 and (9*n+7)//20+1==9*(n+3)//20
 for first in [True,False]:
  if first:a,b,e,g,A=Q('1e-16'),Q('1e-9'),Q('1e-11'),Q('4e-9'),3+Q('5e-11')
  else:a,b,e,g,A=Q('1e-16'),Q('1e-3'),Q('1e-6'),0,Q('3.25')
  C=2+e; S=1+3*a;L=1+b/2;T=1+e+b-7*a
  # Affine size bound, then the small-degree estimate.
  m=Q('0.0175')-Q('36.0075')*a
  assert m*18000>300
  assert m*350>2*(15-Q('12.0375'))+Q('0.0175')+Q('0.035')+Q('36.0075')*e
  assert a*18700<e and 350*a+e<b
  assert 3+3*e<A<2*C
  assert S<L<T and T+1+7*a-b==C
  assert L+b-2*a-e>T and S+b-2*a-e>L
  assert 1+2*b-a-2*e>T
  assert (C+2-2*a+b)>2*C and C+2-2*a-b>A
  assert C+1-a-3*b>C and A+1-a-b+g>2*C
  assert C+1-a+b-2*S==T
  assert C+1-a-b-A>Q('-.26') and Q('-.26')+1+7*a-b>Q('.73')
  assert A+5-a+2*b>4*C and A+3-a-e+2*b>3*C
  if first:
   assert 2*C-T+g>A and 1-a-b+g>S
  else:
   assert b-4*a+2+2*a>C
   assert (b-Q('1e-9'))/3-e-24*Q('1e-9')>0
   assert 48*Q('1e-9')+Q('1e-11')<e
 print("rational comparisons, order bound and reverse construction checked")
def size17():
 # The two-pair case: d=4+j-i, total Z=1+4j+5i.
 def profile(n0,m0,t0,allow):
  rows=[]
  def rec(n,m,t,q):
   if n==m==t==0:
    rows.append(q)
    return
   for v in range(3,n+1):
    for e in range(1,min(m,v-2)+1):
     if (e==1 and v!=3) or e==2:continue
     if e>=3 and v<6:continue
     for c in range(1,min(t,e)+1):
      z=20*c-5*v-4*e
      if z<=3 and (not q or v>=q[-1][0]):
       rec(n-v,m-e,t-c,q+[(v,e,c)])
  rec(n0,m0,t0,[])
  assert all(s in allow for s in rows)
  return rows
 feasible=[]
 for j in range(12):
  for i in range(16):
   if 1+4*j+5*i>3*((4+j-i)//2):continue
   feasible.extend((j,i,v) for v in profile(15-i,11-j,6,[[(15,11,6)],[(3,1,1),(12,10,5)]]))
 assert feasible==[(0,0,[(3,1,1),(12,10,5)]),(0,0,[(15,11,6)])]
 assert len(range(37,4098,20))==204
 print("order 17, two repeated pairs, residual profiles",feasible)
 # In the one-pair case, allocate two columns to F and cover the rest
 # by three exterior points. Check the matching claim on five columns.
 edges=list(combinations(range(5),2))
 for E in combinations(edges,7):
  assert any(set(x).isdisjoint(y) for x,y in combinations(E,2))
def nonlinear_R():
 # The deletion at one repeated end loses three incident edges.
 # At j=1, two weight-three components would require capacity four.
 feasible=[]
 for i,j in product(range(8),range(12)):
  D=3+j-i
  q=D//2
  if 2+4*j+5*i<=min(3*q,2*(2+j)):
   if j==1 and q==2:
    assert 2+4*j+5*i>3+2
   else: feasible.append((i,j))
 assert feasible==[(0,0)]
 assert 96-19>=71 and 96-4*4>=76 and 4<5
 # In K1 and K2 the only edges consisting solely of points of
 # local degree two have different intersection counts from the
 # three exterior edges in the repair gadget.
 def score(E):return sum(bool(a&b) for a,b in combinations(E,2))
 for s,answers in [('134 235 367 468 479 589',[1]),('134 235 367 468 569 789',[3])]:
  K=[set(t) for t in s.split()]
  d=deg(K)
  tests=[]
  for e in K:
   if all(d[x]==2 for x in e):
    adjacent=[f for f in K if f!=e and f&e]
    assert len(adjacent)==3
    tests.append(score(adjacent))
  assert tests==answers
 assert score(list(map(set,['cx1','dy2','cd0'])))==2
 const=2*Q('36.0075')+4*Q('12.0375')+5*Q('0.0175')
 cap=84+Q('24.25')+Q('19.175')
 assert const==Q('120.2525') and cap==Q('127.425')
 assert (cap-const)//Q('0.0175')==409
 assert list(range(37,410,20))[-1]==397 and len(range(37,410,20))==19
 print('one-pair deletion, repaired edges and order <=397 for two pairs checked')

def main():
 if not __debug__:raise RuntimeError("enable assertions")
 weights()
 nonlinear_R()
 size17()
 local()
 masks=normal()
 assert len(masks)==5
 for ms in masks:assert not any(weak(ms))
 print("all",len(masks),"exterior masks excluded")
 print("PASS. Finite checks only. R remains open.")
if __name__=='__main__':main()
