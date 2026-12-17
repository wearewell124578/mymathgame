"""Independent incidence relaxation for the two deletion orders (sections 9, 15).
Only positions known to be present are examined. Slots can be identified.
We do not assume that an exterior pair is disjoint from the template."""
from base59 import *

rows=[
 (0,5,3,8,'2 14 67','9 46 *','479'),
 (0,6,3,8,'7 14 25','4 59 *','479'),
 (0,8,4,5,'6 13 79','9 23 *','367'),
 (1,4,3,8,'1 25 67','6 79 *','569'),
 (1,7,8,3,'9 46 *','6 14 25','569'),
 (1,8,7,4,'9 36 *','6 13 *','235 569'),
 (1,8,4,9,'6 13 *','7 56 *','235 367')]
def reachable(E,s):
 C={s}
 for _ in E:
  C.update(vertices(f for f in E if C&f))
 return C
def extra(K,z,r):
 if deg(K)[r]==3:return [()]
 return [(frozenset((r,*p)),) for p in combinations(set(range(1,14))-{r,z},2)]
def known(K,r,z):
 return {''.join(map(str,sorted(e-{r,z}))) for e in K if r in e}
def mark(C,s,a,b,status,lo,hi,R,E):
 # C is the set of all observed vertices on this side.
 # If this side is one edge, all three positions must be its vertices.
 if status=='S':
  g={s,a,b}
  return C==g and all(lo[i]<=1 for i in g) and all(not f&g or f==g for f in R)
 # The two partners are adjacent. If either one is a leaf,
 # all three are pairwise incompatible, forcing a single edge.
 if hi[a]<2 or hi[b]<2:return False
 if not any(a in f and b in f for f in R):
  if not nonadj(E,a,b) or any(deg(R)[i]>=hi[i] for i in (a,b)): return False
 if status=='H':
  if lo[s]>1:return False
  if any(s in e and e!={s,a,b} for e in R):return False
 return True
def run():
 for i,K in enumerate(Ks):
  swap=[{6:7,7:6,8:9,9:8},{1:2,2:1,4:5,5:4,8:9,9:8}][i]
  assert {frozenset(swap.get(t,t) for t in e) for e in K}==set(K)
  z0=[z for typ,z,*_ in rows if typ==i]
  assert set(z0)|{swap.get(t,t) for t in z0}=={x for x,d in deg(K).items() if d==2}
 for pos,(typ,z,x,t,fx,ft,rr) in enumerate(rows):
  K=Ks[typ]; ctr=Counter()
  assert set(ext(ext(K,x),t))==set(triples(rr))
  for r,form in [(x,fx),(t,ft)]:
   assert known(K,r,z)==set(form.split())-{'*'}
   assert any(b in reachable(ext(K,r),a)
              for a,b in (tuple(e-{r}) for e in K if r in e))
  for X,T in product(extra(K,z,x),extra(K,z,t)):
   E=K+X+T
   if not linear(E) or max(deg(E).values())>3:continue
   if pos==6 and not any(7 in f and 4 in f for f in X): continue
   if not nonadj(E,x,t):
    assert pos==5
    assert any(7 in f and 4 in f and 9 not in f for f in T)
    continue
   cols=[[e-{z,r} for e in E if r in e] for r in (x,t)]
   for L in cols:L.sort(key=len)
   assert all(list(map(len,L))==[1,2,2] for L in cols)
   U,V=map(vertices,cols); W=U|V
   assert len(U)==len(V)==5 and len((U&V)&set(range(3,10)))>=2
   if pos==6:assert {6,7}<=U&V
   ctr['extensions']+=1
   R=ext(ext(E,x),t)
   lo={a:(3-int(a in U)-int(a in V) if 3<=a<=9 else max(1,deg(R)[a])) for a in W}
   hi={a:3-int(a in U)-int(a in V) for a in W}
   for S in subs(W):
    if min(W) not in S:continue
    if any(f&S and f&(W-S) for f in R):continue
    if any(len(f&S)!=1 for L in cols for f in L[1:]):continue
    ctr['cross']+=1
    # A side below 42 forces a nonsingle opposite side of weight >=42.
    for st in [('H','H'),('L','H'),('H','L'),('S','H'),('H','S')]:
     for sing,p,q in cols:
      s=next(iter(sing)); C=S if s in S else W-S
      a,b=next(iter(p&C)),next(iter(q&C))
      if not mark(C,s,a,b,st[int(s not in S)],lo,hi,R,E):break
     else:
      raise AssertionError((pos,X,T,S,st,cols))
  assert ctr['extensions']>0
  print('exchange row',pos+1,dict(ctr),'survivors',0)
if __name__=='__main__':run()
