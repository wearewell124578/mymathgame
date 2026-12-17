"""Arithmetic and finite incidence checks for Draft 59. No induction oracle."""
from itertools import product,permutations,combinations
from collections import Counter
def nums():
 def gain(h,E,a,rho=0):return 168*h+156*E-720*a+72*rho
 def G(n,m,t,k=0):return -gain(n,m,t,k)
 def Z(n,m,t,k=0):return 20*t-5*n-4*m-2*k
 assert [G(*r) for r in [(3,1,1),(8,5,3),(10,7,4),(7,5,3,1),(8,8,4,2)]]==[60,36,108,132,144]
 assert [G(*r) for r in [(2,2,1),(7,6,3),(2,3,1),(3,6,2)]]==[72,48,-84,0]
 assert [gain(2,j,1) for j in [3,4,5]]==[84,240,396]
 assert gain(1,3,1)==-84 and gain(1,3,1,1)==-12
 assert gain(4,3,2)==-300 and gain(3,2,1)==96
 assert gain(7,6,3)==-48 and gain(6,8,3)==96
 assert Z(7,6,3)==1 and Z(10,8,4,-1)==0
 assert Z(3,1,1)==1 and -Z(1,4,1)==1
 assert G(3,6,2)==0 and Z(3,6,2)==1
 w=lambda j:max(0,5*j-1)
 assert list(map(w,range(6)))==[0,4,9,14,19,24]
 best=[0]
 for i in range(1,30):
  best.append(max(best[i-j]+w(j) for j in range(1,min(i,5)+1)))
 assert all(v==5*i-(i+4)//5 for i,v in enumerate(best))
 for c in (28,65):
  feasible=[(j,i) for j in range(1,9) for i in range(4)
            if c+141*j+168*i<=336+84*(j-1)]
  assert feasible==[(1,0),(2,0),(3,0)]
 for p in (120,125,136):
  assert p-346+720>390 and p-346-84+480-20>84
  assert p+60-19-10-84>=65
  for r in range(1,4):
   assert p-48+156*r-5*(2+2*r)>84*(1+r)
  feasible=[]
  for r in (2,3):
   for d in range(r,4):
    for j,eps in product(range(7),range(2)):
     lo=p+156*r-300-48-5*(3*r-d-2)+w(5-d)+141*j+324*eps
     hi=84*(1+eps+min(2*(j+r-2),j+r-1))
     if lo<=hi: feasible.append((r,d,j,eps))
  assert set(feasible)<={(2,2,1,0),(2,3,1,0),(3,3,0,0)}
  feasible=[]
  for j,i in product(range(6),range(3)):
   for a,b in product(range(j+2),repeat=2):
    if a+b>j+1 or a+2*b>j+3:continue
    lo=p+56+141*j+168*i
    hi=84*(1+a+2*b)
    if lo>hi:continue
    if j==1 and (a,b)==(1,1):
     assert lo-168>=136 and lo+15>hi-(12 if p==120 else 0)
     continue
    feasible.append((j,i,a,b))
  assert set(feasible)<={(0,0,0,1),(1,0,0,2),(2,0,1,2)}
 for p in (63,71,85):
  feasible=[(e,i) for e in range(1,12) for i in range(1,5)
            if p-300+156*e+168*i-5*(3*e+2)<=84*e]
  assert set(feasible)<={(1,1)}
 assert 71+84-5+48>168 and 71+12+144-48-5>168
 assert 71+12+72-60-19-5==71
 assert 136-15+48>168 and 128-15+48>=2*77+7
 assert 84-best[5]==60
 assert 252-best[15]==180 and 252-best[9]>204
 assert 252-168-best[11]==32
 assert 96+144-43-best[6]>168 and 96+144-38-best[6]>168
 assert 168-best[10]-84>=36 and 168-best[8]-84>=42
 assert 96-best[12]==39
 gain59=[n for n in range(1,301) if (11*n+24)//20+(n==5)>(94*n+206)//171+(n in (5,36))]
 assert gain59==[56,76,96,116,136,156,176,196,207,216,227,236,247,256,267,276,287,296]
 print('integer gains, transfer, small cuts, arms, exchange, first 300 orders checked')

def hall():
 # 4 columns of sizes 2,2,2,3, three rows using three places per row.
 # If at most one row repeats a column, any other row can take any
 # two of its three columns, leaving a one-to-one allocation.
 ct=Counter()
 empty=frozenset()
 C=set(range(4))
 for r in product(range(3),repeat=9):
  if sorted(Counter(r).values())!=[3,3,3]:continue
  S=[{min(i//2,3) for i,x in enumerate(r) if x==j} for j in range(3)]
  if min(map(len,S))<2 or sum(len(a)==2 for a in S)>1:continue
  for k in range(3):
   if len(S[k])<3:continue
   a,b=[x for i,x in enumerate(S) if i!=k]
   for pair in combinations(S[k],2):
    assert any(i in a and j in b for i,j in permutations(C-set(pair)))
    ct['three rows']+=1
 # 15.1: two rows and at most one exceptional pair to avoid.
 for r in product(range(2),repeat=9):
  if min(r.count(0),r.count(1))<3:continue
  a,b=[{min(i//2,3) for i,x in enumerate(r) if x==j} for j in range(2)]
  if min(len(a),len(b))>=3:
   assert sum(C-set(p)<=b for p in combinations(a,2))>=2
   ct['two rows']+=1
 # Three rows receiving 2,3,3 ends of four pairs (section 13).
 for r in product(range(3),repeat=8):
  if tuple(r.count(i) for i in range(3))!=(2,3,3):continue
  S=[{j//2 for j,x in enumerate(r) if x==i} for i in range(3)]
  if any(len(s)<2 for s in S):continue
  if any(len(S[j])<3 for j in (1,2)):continue
  for j in (1,2):
   for P in combinations(S[j],2):
    assert any(u in S[0] and v in S[3-j] for u,v in permutations(C-set(P)))
    ct['2+3+3']+=1
 print('finite assignments',dict(ct))
if __name__=='__main__':
 nums()
 hall()
