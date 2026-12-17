from base59 import *
from itertools import combinations,product
def supports(degrees=(2,2,2,2)):
 masks=sorted(range(1,15),key=lambda m:(-m.bit_count(),m))
 def extend(need,chosen,start):
  if not any(need):
   yield chosen
   return
  for i in range(start,len(masks)):
   t=masks[i]
   rest=[n-(t>>k & 1) for k,n in enumerate(need)]
   if min(rest)>=0:yield from extend(rest,chosen+(t,),i)
 for support in extend([2*d for d in degrees],(),0):
  sets=[tuple(i+4 for i,t in enumerate(support) if t & (1<<c)) for c in range(4)]
  yield support,sets
def match(*q):
 if len(q)==2:return ((q,),)
 a,b,c,d=q
 return ((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))
def ops(tri,mm,counts,pairs,mode=0):
 for x in tri:
  y,z=[k for k in tri if k!=x]
  if any(sorted(a+b)==sorted(sum(mm[x],())) for a in mm[y] for b in mm[z]):return [()]
 choices=[]
 for i in set.intersection(*[set(sum(mm[t],())) for t in tri]):
  p=tuple(sorted(a+b-i for t in tri for a,b in mm[t] if i in (a,b)))
  if mode>=1 and any(counts[x]>=3 for x in p):continue
  if mode>=2 and any(e in pairs for e in combinations(p,2)):continue
  choices.append(p)
 return choices
def run(dd):
 c=Counter()
 for su,sets in supports(dd):
  c['supports']+=1
  counts=Counter(i for a in sets for i in a)
  for mm in product(*(match(*a) for a in sets)):
   pairs=set(e for m in mm for e in m)
   if len(pairs)<sum(dd):continue
   c['linear']+=1
   choices=[]
   for tri in combinations(range(4),3):
    optns=ops(tri,mm,counts,pairs,2)
    if not optns:break
    choices.append(optns)
   if len(choices)<4:continue
   c['possible']+=1
   for a in product(*choices):
    caps=set(a)-{()}
    E=tuple(frozenset((t,*p)) for t in range(4) for p in mm[t])+tuple(map(frozenset,caps))
    if not linear(E) or max(deg(E).values())>3:continue
    c['joint']+=1
    # We have made no F-free assumption on E. A radial witness was
    # preferred if available, so no unnecessary caps were inserted.
    assert dd==(2,2,2,2) and not caps
    assert len(E)==8 and len(vertices(E))==10 and min(deg(E).values())>=2
    W={x for x in vertices(E)-set(range(4)) if deg(E)[x]<3}
    assert len(W)==2
    for t in range(4):
     R=ext(E,t)
     assert len(R)==6
     redundant=[e for e in R if all(cost(R,W,S)==cost(tuple(f for f in R if f!=e),W,S) for S in subs(W))]
     assert redundant
     c['deletions']+=1
 print('colours',dd,dict(c))
 return c
if __name__=='__main__':
 c=run((2,2,2,2))
 assert c['supports']==3217 and c['joint']==6
 for i in range(1,5):
  assert not run((1,)*i+(2,)*(4-i))['joint']
