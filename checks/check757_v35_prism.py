"""Integer certificates for the prism family. Python 3.10 or newer, no dependencies."""
from itertools import combinations, combinations_with_replacement
from math import comb

D=2926
T=[
 (1326,916,522,162),
 (1189,369,1044,324),
 (1463,1463,0,0),
 (1354,622,725,225),
 (1740,540,493,153),
 (2926,0,0,0),
 (1382,328,928,288),
 (638,198,1595,495),
 (0,2926,0,0),
 (2126,458,261,81),
 (870,270,978,808),
 (0,0,1463,1463),
 (841,261,1238,586),
 (0,0,2926,0),
 (812,252,1498,364),
 (0,0,0,2926),
 (435,135,1952,404)]
I=(2,5,8,11,13,15)
O=(3,6,0,12,14,10)
J=[i for i in range(17) if i not in I]
S=[T[i] for i in (6,0,14,10)]
# Each ordered triple has its middle index at the arithmetic mean.
AP=[(1,0,2),(0,3,6),(4,1,7),(5,2,8),(9,4,3),(9,6,7),(0,9,5),
    (4,10,11),(10,12,14),(13,11,15),(16,7,12),(16,14,1),(10,16,13)]
def scale(k,u):
 return tuple(k*x for x in u)
def plus(u,v):
 return tuple(x+y for x,y in zip(u,v))
def act(u,M=S):
 return tuple(sum(x*y for x,y in zip(u,col)) for col in zip(*M))
def local():
 assert all(min(u)>=0 and sum(u)==D for u in T)
 assert all(plus(T[x],T[z])==scale(2,T[y]) for x,y,z in AP)
 assert all(act(T[i])==scale(D,T[o]) for i,o in zip(I,O))
 assert D==2*7*11*19
def window():
 high=[act(scale(4,T[i]))for i in J]
 ends=[act(u)for u in [scale(2,T[3]),scale(2,T[12]),plus(T[3],T[12])]]
 older=[scale(4*D,T[i])for i in J]
 R=high+ends+older+[(0,0,0,0)]
 assert len(R)==26
 def sig(v):
  for _ in range(8):v=act(v)
  return tuple(z%(1463**2)for z in v)
 pairs=[(i,plus(R[i],R[j]))for i,j in combinations_with_replacement(range(26),2)]
 assert len(pairs)==351
 grouped={}
 for i,w in pairs:grouped.setdefault(sig(w),[]).append((i,w))
 assert all(not any(i<14 for i,_ in g)or len(set(w for _,w in g))==1
            for g in grouped.values())
 print('Window labels, pair sums, residue classes:',len(R),len(pairs),len(grouped))

def family(k,verify=False):
 """Return explicit integer coordinates. Each inductive column has 11 new points."""
 assert k>=2
 scale0=4*D**k
 state=[scale(scale0,row)for row in zip(*[tuple(int(i==j) for j in range(4))for i in range(4)])]
 coords=[]
 edges=set()
 for j in range(k):
  raw=[act(t,state)for t in T]
  assert all(x%D==0 for row in raw for x in row)
  Y=[tuple(x//D for x in row)for row in raw]
  if j==0:
   start=[Y[i]for i in I]
   coords.extend(start)
  else:
   assert end==[Y[i]for i in I]
  coords.extend(Y[i]for i in J)
  end=[Y[i]for i in O]
  state=[Y[i]for i in (6,0,14,10)]
  edges.update(frozenset(Y[i]for i in e)for e in AP)
 def mid(u,v):
  assert all(w%2==0 for w in plus(u,v))
  w=tuple(x//2 for x in plus(u,v))
  edges.add(frozenset((u,v,w)))
  return w
 p=mid(start[2],end[0]);q=mid(start[5],end[3]);r=mid(p,q)
 coords.extend([p,q,r])
 assert len(coords)==11*k+9 and len(edges)==11*k+5
 if verify:
  assert len(set(coords))==len(coords)
  pairs={plus(u,v):(u,v)for u,v in combinations(coords,2)}
  assert len(pairs)==comb(len(coords),2)
  triples={frozenset((*pairs[scale(2,u)],u)) for u in coords if scale(2,u)in pairs}
  assert triples==edges
  assert all(len(u&v)<=1 for u,v in combinations(edges,2))
  print('k, points, distinct pair sums, APs:',k,len(coords),len(pairs),len(triples))
 B=2*scale0+1
 return [sum(x*B**i for i,x in enumerate(row))for row in coords]

def cover_check():
 # The potential increase bound only needs a single tile.
 inputs=set(I);outputs=set(O);middle={1,4,7,9,16}
 assert inputs|outputs|middle==set(range(17))
 valid=0
 for n in range(1<<17):
  C={i for i in range(17) if n>>i&1}
  if not all(C.intersection(e) for e in AP):continue
  valid+=1
  assert len(C-inputs)>=4+(len(C&outputs)>2)-(len(C&inputs)>2)
 assert valid>0
 print('Local covers:',valid)
 for k in (2,3,4,9):
  # Independent integer check of the end cap and the displayed cover.
  W=family(k)
  Y=dict(zip(I,W[:6]))
  E=set()
  C={Y[8],Y[13],W[-2]}
  for s in range(k):
   Y.update(dict(zip(J,W[6+11*s:6+11*(s+1)])))
   C.update(Y[i] for i in (0,4,7,14))
   E.update(frozenset(Y[i] for i in r) for r in AP)
   Y=dict(zip(I,[Y[i] for i in O]))
  E.update(map(frozenset,[(W[2],Y[2],W[-3]),(W[5],Y[11],W[-2]),tuple(W[-3:])]))
  assert len(set(W))==11*k+9 and len(E)==11*k+5
  assert len(C)==4*k+3 and all(C&e for e in E)
  if k<=3:assert all(len({abs(x-y) for x,y in combinations(g,2)})>=5 for g in combinations(W,4))
  assert {frozenset((x,y,(x+y)//2)) for x,y in combinations(W,2) if (x+y)%2==0 and (x+y)//2 in W}==E
 print('Finite integer and cover checks passed')

if __name__=='__main__':
 if not __debug__:raise RuntimeError('Enable assertions')
 local()
 window()
 for k in (2,3):family(k,True)
 cover_check()
 print('PRISM CHECKS PASSED')
