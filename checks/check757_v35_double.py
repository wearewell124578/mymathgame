"""Check all two-centre configurations on a pair of parallel edges in section 5."""
from itertools import combinations,product

def matchings(v):
 if len(v)==0:
  yield ()
  return
 for k in range(1,len(v)):
  a,b=v[0],v[k]
  if a//3==b//3:continue
  if a in U and b in U or a in V and b in V:continue
  for m in matchings(v[1:k]+v[k+1:]):yield ((a,b),)+m
L=[set(range(3*i,3*i+3))for i in range(4)]
U={0,3,6}
V={1,4,9}
leaves={2,5,8,11}
def bad(s):
 D={x//3 for x in s}
 if len(D)!=3:return 1
 if D=={0,1,2}:return not(U&set(s))
 if D=={0,1,3}:return not(V&set(s))
 return not((U|V)&set(s))
def ok(z):
 return all(any(x in z for x in e)for e in L+[U,V])
oksets=[set(z)for z in combinations(range(12),5)if ok(set(z))]
def get():
 bads=[]
 for vs in combinations(range(12),6):
  for m in matchings(vs):
   if len(set(x//3 for x in vs))<3:continue
   if not all(bad(s)for s in product(*m)):continue

   covers={i for i,z in enumerate(oksets) if all(z.intersection(e)for e in m)}
   bads.append((set(vs),set(m),covers))
 return bads

def main():
 bs=get()
 assert len(bs)==102
 total=exceptions=0
 for (a,m,c),(b,p,d) in combinations(bs,2):
  if ((a&b)-leaves) or (m&p):continue
  assert {x//3 for x in (a|b)}==set(range(4))
  total+=1
  if not (c&d):
   exceptions+=1
   assert a|b==set(range(12))
  else:
   z=oksets[min(c&d)]
   assert len(z)==5 and ok(z) and all(z.intersection(e)for e in m|p)
 assert (total,exceptions)==(664,8)
 print('Single, pairs, five-point covers, exceptions:',len(bs),total,total-exceptions,exceptions)
 print('All pairs use four triples. All exceptions use all twelve labels.')

if __name__=='__main__':
 if not __debug__:raise SystemExit('Do not disable assertions')
 main()
