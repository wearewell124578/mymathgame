# Erdős #757 · Finite checks for Drafts 59R, 60R and 61R

wearewell124578 · 17 December 2026 · AI-assisted research submitted for review

The mathematical arguments are in the three accompanying manuscripts. This appendix contains reproducible code for their finite steps. No input from earlier drafts, Lean project, third-party library or online service is needed. Passing these checks does not verify an induction.

## Reproduction

Save each Python block under its heading in the same empty directory. Use Python 3.10 or later with assertions enabled. Run the commands below in order. The first command creates the six witness records from the formulas in §19. The second checks those records and all 49,505,015 four-point subsets.

    python witness59.py --write
    python verify59.py --brute
    python audit757.py
    python small757.py
    python verify757_v60.py
    python verify757_v61.py

The first three commands are sufficient for the finite steps of Draft 59R. The fourth is an additional search for small counterexamples. The final two relate to the later notes. Their results are not inputs to Draft 59R.

## What to check

* Draft 59R §§3–8 use two templates, prescribed-point tests, two attachment patterns and a four-colour search. The second implementation in audit757.py constructs the shared supports first and searches directly for transversal edges. It evaluates all four boundary states by subsets. Both methods leave six cases and remove all six by checking each of four possible deletions.
* The exchange table in §§9 and 15 is checked for seven rows, including the alternate choice. For §12, exact rational row reduction handles the two forbidden configurations. For §19, the two upper-bound computations are a layer recurrence and binary variable elimination. A direct pair-sum test and a separate positive-difference test check the exhibited subsets.
* The small-system search covers connected critical linear triple systems of maximum degree at most three through nine edges. There are 1,125 isomorphism classes of such blocks in the search. The final stage discards systems with two leaves on an edge. Every earlier stage keeps noncritical parents for extension.
* Draft 60R uses the parameter 1/20 throughout. The arithmetic verifier uses exact rational numbers. The new subcubic coefficient is 7922/14403.
* Draft 61R §8 uses all bijections between common edge sets. A second search builds the missing triples on seven points directly. The two searches agree after fixing all existing vertices and identifying permutations of new vertices. Saturated proper components on 8 or 12 points are discarded before intersecting the remaining copies. The one-pair exclusion and the two-pair bound also use the mathematical arguments in §9. The finite obstruction problem has not been exhausted.

## Selected output

### verify59.py

```text
Running templates59.py
template 1 internal triples 8 bad pairs [[5, 8], [5, 9], [6, 7], [6, 8], [7, 9]] two external edges [(56, 8), (57, 9), (69, 7), (78, 6)]
template 2 internal triples 7 bad pairs [[4, 8], [5, 9], [7, 8], [7, 9]] two external edges [(47, 8), (57, 9)]
14-point extensions of type 1 {'linear': 95}
14-point extensions of type 2 {'linear': 94}
Running colours59.py
colours (2, 2, 2, 2) {'supports': 3217, 'linear': 164160, 'possible': 6, 'joint': 6, 'deletions': 24}
colours (1, 2, 2, 2) {'supports': 1071, 'linear': 18600}
colours (1, 1, 2, 2) {'supports': 415, 'linear': 2428}
colours (1, 1, 1, 2) {'supports': 196, 'linear': 369}
colours (1, 1, 1, 1) {'supports': 124, 'linear': 69}
Running real59.py
F {'choices': 54, 'equal coordinates': 30, 'extra sums': 24}
Q8 {'choices': 95, 'equal coordinates': 35, 'extra sums': 60}
H8* after deleting 2 edges {'F': 24, 'Q8': 4}
repair profiles checked
Running exchange59.py
exchange row 1 {'extensions': 21, 'cross': 52} survivors 0
exchange row 2 {'extensions': 21, 'cross': 26} survivors 0
exchange row 3 {'extensions': 20, 'cross': 26} survivors 0
exchange row 4 {'extensions': 20, 'cross': 50} survivors 0
exchange row 5 {'extensions': 20, 'cross': 25} survivors 0
exchange row 6 {'extensions': 350, 'cross': 309} survivors 0
exchange row 7 {'extensions': 90} survivors 0
Running bounds59.py
integer gains, transfer, small cuts, arms, exchange, first 300 orders checked
finite assignments {'three rows': 6480, 'two rows': 304, '2+3+3': 1152}
Running witness59.py
56 layers 7 quadruples 367290 APs 54 h 32 width 5
76 layers 9 quadruples 1282975 APs 73 h 43 width 5
96 layers 11 quadruples 3321960 APs 92 h 54 width 5
116 layers 13 quadruples 7160245 APs 113 h 65 width 5
136 layers 15 quadruples 13633830 APs 134 h 76 width 5
156 layers 18 quadruples 23738715 APs 154 h 87 width 5
PASS. Finite computations only. The inductive proof requires mathematical review.
```

### audit757.py

```text
interface estimates and two cases in 11.4 checked
Rebuilt all APs by triples. Six Sidon witnesses checked by positive differences.
(2, 2, 2, 2) {'supports': 3217, 'linear': 164160, 'joint': 6, 'Q': 24}
(1, 2, 2, 2) {'supports': 1071, 'linear': 18600}
(1, 1, 2, 2) {'supports': 415, 'linear': 2428}
(1, 1, 1, 2) {'supports': 196, 'linear': 369}
(1, 1, 1, 1) {'supports': 124, 'linear': 69}
PASS. Additional finite assertions only.
```

### small757.py

```text
1 representatives (last stage pruned) 1 {'blocks': 1, 'capacity1': 1, 'with_F': 0, 'with_K': 0}
2 representatives (last stage pruned) 1 {}
3 representatives (last stage pruned) 3 {'blocks': 1, 'capacity1': 1, 'with_F': 0, 'with_K': 0}
4 representatives (last stage pruned) 9 {}
5 representatives (last stage pruned) 33 {'blocks': 6, 'capacity1': 5, 'with_F': 1, 'with_K': 0}
6 representatives (last stage pruned) 174 {'blocks': 5, 'capacity1': 4, 'with_F': 0, 'with_K': 0}
7 representatives (last stage pruned) 1129 {'blocks': 52, 'capacity1': 50, 'with_F': 0, 'with_K': 2}
8 representatives (last stage pruned) 9189 {'blocks': 251, 'capacity1': 247, 'with_F': 20, 'with_K': 37}
9 representatives (last stage pruned) 36698 {'blocks': 809, 'capacity1': 802, 'with_F': 0, 'with_K': 10}
PASS. Connected critical linear subcubic systems through 9 edges: 1125
```

### verify757_v60.py

```text
small cuts [(2, 2, 1, 0), (2, 3, 1, 0), (3, 3, 0, 0)] [(0, 0, 0, 1), (1, 0, 0, 2), (1, 0, 1, 1), (2, 0, 1, 2)]
critical margins 3/10 17/40
lower coefficient 7922/14403 excess over 11/20 7/288060
PASS. Arithmetic only.
```

### verify757_v61.py

```text
rational comparisons, order bound and reverse construction checked
one-pair deletion, repaired edges and order <=397 for two pairs checked
order 17, two repeated pairs, residual profiles [(0, 0, [(3, 1, 1), (12, 10, 5)]), (0, 0, [(15, 11, 6)])]
F pairs, up to relabelling only the new vertices {3: 12, 1: 2, 2: 2}
shared edges, union order/size, all thirds, unsaturated thirds, surviving shared points
(1, 11, 9, 6, 0, 3) multiplicity 2
(2, 8, 8, 6, 0, 6) multiplicity 2
(3, 8, 7, 6, 1, 5) multiplicity 12
all 5 exterior masks excluded
PASS. Finite checks only. R remains open.
```

## Source files

### base59.py

```python
"""Small finite triple systems. Python 3.10+, no third-party dependencies."""
from collections import Counter
from itertools import combinations, permutations, product
from functools import lru_cache

def triples(s):
    return tuple(frozenset(map(int,t)) for t in s.split())
F = triples("012 034 056 135 246")
Q8 = triples("012 034 056 723 745 761")
K1 = triples("134 235 367 468 479 589")
K2 = triples("134 235 367 468 569 789")
Ks = K1,K2
Tens = tuple(triples("012")+K for K in Ks)
H8 = F+triples("147 257 367")

def vertices(E):
    return frozenset().union(*E)
def deg(E):
    return Counter(i for e in E for i in e)
def linear(E):
    return all(len(a&b)<=1 for a,b in combinations(E,2))
def nonadj(E,x,y):
    return x!=y and not any(x in e and y in e for e in E)
def subs(S):
    for i in range(len(S)+1):
        yield from map(frozenset,combinations(S,i))
def covers(E,C):
    return all(e&C for e in E)
def sols(E,k,S=None):
    return [frozenset(t) for t in combinations(vertices(E) if S is None else S,k)
            if covers(E,set(t))]
def opt(E):
    for i in range(len(E)+1):
        L=sols(E,i)
        if L:
            return L
@lru_cache(maxsize=100000)
def tau(E):
    if not E:
        return 0
    e=min(E,key=lambda a:len(a))
    return 1+min(tau(tuple(f for f in E if i not in f)) for i in e)
def critical(E):
    return all(tau(E[:i]+E[i+1:])<tau(E) for i in range(len(E)))
def sparse(E):
    for k in range(1,len(E)+1):
        if any(len(vertices(A))<k+2 for A in combinations(E,k)):
            return False
    return True
def config(E,n):
    # Linear {3}-graphs with degree multiset (3,2^6) or (3,3,2^6).
    if len(vertices(E))!=n or not linear(E):
        return False
    if sorted(deg(E).values())!=[2]*6+[3]*(n-6):
        return False
    if n==7:
        return True
    a,b=[x for x,d in deg(E).items() if d==3]
    return nonadj(E,a,b)
def hasF(E):
    return any(config(A,7) for A in combinations(E,5))
def interfaces(E):
    for n in range(1,1+len(E)//2):
        for I in combinations(E,n):
            yield vertices(I)&vertices(set(E)-set(I)),I
def cost(E,S,chosen):
    # Charge chosen boundary points separately from interior points.
    R=tuple(e-set(S) for e in E if not e & set(chosen))
    return 10**5 if any(not e for e in R) else tau(R)
def ext(E,p):
    return tuple(e for e in E if p not in e)
```

### templates59.py

```python
from base59 import *

def verify_templates():
    assert not any(len(W)<3 for W,A in interfaces(F))
    for i,(K,T) in enumerate(zip(Ks,Tens),1):
        D=deg(K)
        S=frozenset(range(3,10))
        L=frozenset(x for x in S if D[x]==2)
        assert all(len(e)==3 and max(D[x] for x in e)==3 for e in K if 1 in e or 2 in e)
        assert len(L)==5 and D[3]==3 and linear(K)
        assert tau(K)==3 and not critical(K)
        cuts=[tuple(A) for W,A in interfaces(K) if len(W)<=2]
        assert set(cuts)=={K[:1],K[1:2]}
        for (f,) in cuts:
            W=f&vertices(tuple(g for g in K if g!=f))
            assert len(W)==2 and max(D[t] for t in W)==3
        assert D[1]==D[2]==1 and not any({1,2}<=e for e in K)
        C=sols(K,3,S)
        for B in subs((1,2)):
            assert cost(K,{1,2},B)==(2 if len(B)==2 else 3)
        assert all(not covers(K,{1,2,3,x}) for x in S if x!=3)
        for x in L:
            assert any(x in c for c in C)
        for q in combinations(L,3):
            assert any(len(c&set(q))>=2 for c in C)
            assert any(set(q)<=c for c in sols(K,4,S))
        bad=[set(q) for q in combinations(L,2) if not any(set(q)<=c for c in C)]
        for q in bad:
            assert any(covers(K,{b,x}|q) for b in (1,2) for x in S-q)
        for A,B in combinations(combinations(L,2),2):
            if set(A).isdisjoint(B):
                assert any(any({a,b}<=c for c in C) for a,b in product(A,B))
        for x in L:
            assert sum(x in q for q in bad)<=2
        table=[]
        for p,q in combinations(sorted(L),2):
            if not nonadj(K,p,q): continue
            for s in sorted(L-{p,q}):
                if any(s in c and ({p,q}&c) for c in C): continue
                table.append((10*p+q,s))
                for b in (1,2):
                    assert any(covers(K,c|{b}) and s in c and ({p,q}&c)
                               for c in map(set,combinations(S,3)))
        assert table==[[(56,8),(57,9),(69,7),(78,6)],[(47,8),(57,9)]][i-1]
        assert tau(T)==4 and critical(T) and sparse(T) and not hasF(T)
        assert [x for x,d in deg(T).items() if d==1]==[0]
        assert all(cost(T,{0,1},B)+len(B)==4+(len(B)==2) for B in subs({0,1}))
        assert all(len(W)>=3 or A in (K[:1],K[1:2]) for W,A in interfaces(K))
        for w in (1,2):
            U=ext(K,w)
            a,b=next(e-{w} for e in K if w in e)
            assert tau(U)==3 and len(vertices(U))==8 and not hasF(U)
            assert any(3-w in c for c in opt(U))
            assert any({a,b}<=c for c in opt(U)) or all(
                any(y in c and c & {a,b} for c in opt(U))
                for y in vertices(U)-{a,b} if deg(U)[y]<=2)
        print('template',i,'internal triples',len(C),'bad pairs',sorted(sorted(q) for q in bad),
              'two external edges',table)
def fourteen():
    # Q has one leaf r. Recover J by adding one member a with two links
    # and the arms uar,vbr and zuv. In particular b is untouched by the links.
    for i,Q in enumerate(Tens,1):
        n=Counter()
        r=0
        a,u,v,z=range(10,14)
        V=sorted(x for x,d in deg(Q).items() if d==2)
        for b in V:
            if not nonadj(Q,b,r): continue
            for links in combinations([q for q in combinations(set(V)-{b},2) if nonadj(Q,*q)],2):
                if set.intersection(*map(set,links)): continue
                J=Q+tuple(frozenset(e) for e in
                          [(a,*p) for p in links]+[(u,a,r),(v,b,r),(z,u,v)])
                assert linear(J) and max(deg(J).values())<=3 and len(vertices(J))==14
                n['linear']+=1
                if tau(J)!=6: continue
                n['tau6']+=1
                if hasF(J): continue
                n['Ffree']+=1
                assert not critical(J)
        assert n['linear']==[95,94][i-1] and not n['tau6']
        print('14-point extensions of type',i,dict(n))
if __name__=='__main__':
    verify_templates()
    fourteen()
```

### colours59.py

```python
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
```

### real59.py

```python
from base59 import *
from fractions import Fraction

def rref(rows):
    mat=[list(map(Fraction,row)) for row in rows]
    piv=[]
    for j in range(len(mat[0])):
        h=len(piv)
        b=next((i for i in range(h,len(mat)) if mat[i][j]),None)
        if b is None:continue
        mat[h],mat[b]=mat[b],mat[h]
        v=mat[h][j]
        mat[h]=[z/v for z in mat[h]]
        for i in range(len(mat)):
            if i!=h and mat[i][j]:
                mat[i]=[x-mat[i][j]*y for x,y in zip(mat[i],mat[h])]
        piv.append(j)
    return mat,piv

def forbidden(E):
    n=len(vertices(E))
    assert vertices(E)==set(range(n)) and n==len(E)+2 and linear(E)
    assert all(len(W)>=3 for W,A in interfaces(E))
    ct=Counter()
    for mids in product(*E):
        if len(set(mids))!=len(E):continue
        ct['choices']+=1
        mat,piv=rref([[-2 if i==m else int(i in e) for i in range(n)] for e,m in zip(E,mids)])
        free=[i for i in range(n) if i not in piv]
        coords=[tuple(-mat[piv.index(i)][j] if i in piv else int(i==j) for j in free)
                for i in range(n)]
        if len(set(coords))<n:
            ct['equal coordinates']+=1
            continue
        sums=Counter(tuple(x+y for x,y in zip(coords[i],coords[j]))
                     for i in range(n) for j in range(i+1))
        collisions=sum(a*(a-1)//2 for a in sums.values())
        assert collisions>len(E)
        ct['extra sums']+=1
    return dict(ct)

def h8():
    assert critical(H8) and tau(H8)==4 and linear(H8)
    assert all(any({a,b}<=s for s in opt(H8)) for a,b in combinations(range(8),2))
    assert all(hasF(tuple(f for f in H8 if f!=e)) for e in H8)
    count=Counter()
    for p,q in combinations(H8,2):
        R=tuple(f for f in H8 if f not in (p,q))
        if p&q:
            assert hasF(R)
            count['F']+=1
        else:
            assert config(R,8) and not hasF(R)
            count['Q8']+=1
    assert count=={'F':24,'Q8':4}
    return dict(count)

def repair():
    for T in Tens:
        assert sparse(T) and not hasF(T) and not any(config(A,8) for A in combinations(T,6))
    K=Tens[0]
    for B in subs({0,1,2}):
        actual=min(len(B|C) for C in opt(K) if True) # Upper bound; check exactly below.
        t=min(len(C) for C in subs(vertices(K)) if B<=C and covers(K,C))
        assert t==4+int(0 in B and bool(B&{1,2}))
        assert actual>=t

if __name__=='__main__':
    print('F',forbidden(F))
    print('Q8',forbidden(Q8))
    print('H8* after deleting 2 edges',h8())
    repair()
    print('repair profiles checked')
```

### exchange59.py

```python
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
```

### bounds59.py

```python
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
```

### witness59.py

```python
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
```

### verify59.py

```python
"""Run the independent finite checks for Draft 59. Pass --brute for distances."""
import argparse, subprocess, sys
from pathlib import Path

def main():
    if sys.version_info < (3,10) or not __debug__ or sys.flags.optimize:
        raise SystemExit("Use unoptimized Python 3.10 or newer.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--brute',action='store_true',help='also check distances on all 4-subsets')
    opts=parser.parse_args()
    base=Path(__file__).resolve().parent
    for key in ('templates','colours','real','exchange','bounds','witness'):
        name=key+'59.py'
        print('Running',name,flush=True)
        cmd=[sys.executable,'-E','-B',str(base/name)]
        if key=='witness' and opts.brute:
            cmd.append('--brute')
        subprocess.run(cmd,cwd=base,check=True)
    print('PASS. Finite computations only. The inductive proof requires mathematical review.')
if __name__=='__main__':
    main()
```

### audit757.py

```python
"""Extra finite checks for 59R. Standard library. No imports from the initial verifier."""
from itertools import combinations, permutations, product
from collections import Counter
from math import comb
import json
from pathlib import Path

def supports(d):
    # First enumerate only the ten types of *shared* endpoints.
    # The four singleton multiplicities are then forced.
    shared = list(combinations(range(4), 3)) + list(combinations(range(4), 2))
    def go(i, need, sets):
        if i == len(shared):
            yield sets + tuple((v,) for v in range(4) for _ in range(need[v]))
            return
        U = shared[i]
        for b in range(min(need[v] for v in U) + 1):
            yield from go(i+1, [n-b*(v in U) for v,n in enumerate(need)], sets+(U,)*b)
    yield from go(0,[2*x for x in d],())

def split(t):
    if not t:
        yield ()
        return
    for j in range(1,len(t)):
        for tail in split(t[1:j]+t[j+1:]):
            yield ((t[0],t[j]),)+tail

def choices(col, E, adjacent, deg):
    # Build the new edge. If this is a spoke, find two *existing*
    # disjoint transversal edges. If this is a cap, complete the other cap.
    triple=frozenset(col)
    for x in triple:
        star=[e for e in E if x in e]
        if len(star)!=2:continue
        U=(star[0]|star[1]|triple)-{x}
        if len(U)!=6:continue
        if any(e<=U and U-e in E for e in E):
            return [None]
    out=[]
    for x in set.intersection(*(adjacent[t] for t in triple)):
        star=[e for e in E if x in e]
        if len(star)!=3:continue
        target=frozenset().union(*star)-triple-{x}
        if len(target)!=3 or any(deg[t]==3 for t in target):continue
        if all(not (target-{t})&adjacent[t] for t in target):
            out.append(target)
    return out

def profiles(H,W):
    # Brute force the full vertex power set, even when the deleted
    # edge would have been the sole remaining use of a vertex.
    V=sorted(frozenset().union(*H)|W)
    holes={None: {}}
    holes.update({f:{} for f in H})
    for i in range(len(V)+1):
        for S in combinations(V,i):
            A=frozenset(S)
            bad=[f for f in H if not A&f]
            if len(bad)>1:continue
            for f in bad or holes:
                holes[f].setdefault(W&A,i)
    assert len(holes[None])==4
    return [e for e in H if holes[e]==holes[None]]

def colours(d):
    c=Counter()
    for sup in supports(d):
        c['supports']+=1
        D=[tuple(4+i for i,u in enumerate(sup) if t in u) for t in range(4)]
        for pairs in product(*(split(s) for s in D)):
            if len(set().union(*pairs))!=sum(d):continue
            c['linear']+=1
            E={frozenset((t,*p)) for t in range(4) for p in pairs[t]}
            deg=Counter(x for e in E for x in e)
            adj=[set() for _ in range(4+len(sup))]
            for f in E:
                for x in f:adj[x].update(f-{x})
            opts=[]
            for tri in combinations(range(4),3):
                a=choices(tri,E,adj,deg)
                if not a:break
                opts.append(a)
            if len(opts)!=4:continue
            for caps in product(*opts):
                U=E|{f for f in caps if f is not None}
                if any(len(e&g)>1 for e,g in combinations(U,2)):continue
                if max(Counter(x for e in U for x in e).values())>3:continue
                c['joint']+=1
                assert U==E and len(deg)==10 and min(deg.values())>=2
                W=frozenset(x for x in deg if x>=4 and deg[x]==2)
                assert len(W)==2
                for x in range(4):
                    H={e for e in E if x not in e}
                    assert profiles(H,W)
                    c['Q']+=1
    print(d,dict(c),flush=True)
    return tuple(c[k] for k in ['supports','linear','joint','Q'])

def interfaces():
    # Exact two-interface variants of the criticality test (5.1, 15.3).
    for j in range(1,20):
        assert 28+141*j>84*(1+j)
        if j>1:assert 26+141*j>84*(1+j)
        if j>3:assert 65+141*j>336+84*(j-1)
        else:assert 65+141*j>84*(j+2-(j==1))
    # Section 11.4: the introduced leaf edge and the retained 056.
    for i,row in enumerate(['134 235 367 468 479 589','134 235 367 468 569 789']):
        K=[set(map(int,s)) for s in row.split()]
        d=Counter(x for e in K for x in e)
        # A boundary p, 0 degree 2 and a degree 3 in the new copy.
        only=[]
        for e in K:
            for p,t,a in permutations(e):
                if (d[p],d[t],d[a])!=(1,2,3):continue
                if any(t in f and max(d[x] for x in f)==2 for f in K):only.append((p,t,a))
        assert only==([(2,5,3)] if i==0 else [])
        # p6z present, so old 0 must also be adjacent to old 6.
        for e in K:
            for z,p,s in permutations(e):
                if (d[z],d[p],d[s])!=(1,2,3):continue
                f=next(f for f in K if p in f and f!=e)
                for t in f-{p}:
                    if d[t]==2:assert not any({s,t}<=g for g in K)
    print('interface estimates and two cases in 11.4 checked')

def examples():
    data=json.loads((Path(__file__).parent/'witness59.json').read_text(encoding='utf8'))
    assert [(row['N'],row['h']) for row in data]==[(56,32),(76,43),(96,54),(116,65),(136,76),(156,87)]
    for row in data:
        N=row['N']; A=row['points']
        assert len(A)==N and A==sorted(set(A))
        E=[list(t) for t in combinations(range(N),3) if A[t[0]]+A[t[2]]==2*A[t[1]]]
        assert E==row['progressions']
        S=[A[i] for i in row['sidon_indices']]
        assert len(S)==(11*N+24)//20==row['h']
        assert len({abs(x-y) for x,y in combinations(S,2)})==comb(len(S),2)
    print('Rebuilt all APs by triples. Six Sidon witnesses checked by positive differences.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not use -O')
    interfaces()
    examples()
    expected=[(3217,164160,6,24),(1071,18600,0,0),(415,2428,0,0),(196,369,0,0),(124,69,0,0)]
    for i,goal in enumerate(expected):
        assert colours((1,)*i+(2,)*(4-i))==goal
    print('PASS. Additional finite assertions only.')
```

### small757.py

```python
"""Small systems crosscheck, Drafts 59R and 60R.
A point is coded by the bit mask of its incident edges. An edge is
therefore a bit column. Isomorphisms are permutations of the columns.
Only the Python standard library is required.
"""
from itertools import combinations
from collections import Counter
from functools import lru_cache

def bits(x):
    while x:
        b=x&-x
        yield b
        x^=b

def canonical(P,m):
    # Permutation-invariant equitable refinement, then individualize
    # every choice in the first unresolved cell. Equal terminal encodings
    # give an explicit isomorphism, so no nonisomorphic records coalesce.
    I=tuple(1<<j for j in range(m))
    V={b:tuple(p for p in P if p&b) for b in I}
    def step(parts):
        while True:
            out=[]
            for mask in parts:
                if mask&(mask-1)==0:
                    out.append(mask)
                    continue
                groups={}
                for b in bits(mask):
                    sig=tuple(sorted(tuple((p&c).bit_count() for c in parts) for p in V[b]))
                    groups[sig]=groups.get(sig,0)|b
                out.extend(groups[k] for k in sorted(groups))
            if len(out)==len(parts):break
            parts=out
        if len(parts)==m:
            M=dict(zip(parts,I))
            return tuple(sorted(sum(M[b] for b in bits(p)) for p in P))
        j=min((k for k in range(len(parts)) if parts[k].bit_count()>1),
              key=lambda k:(parts[k].bit_count(),k))
        return min(step(parts[:j]+[b,parts[j]^b]+parts[j+1:]) for b in bits(parts[j]))
    return step([(1<<m)-1])

def children(P,m):
    t=1<<m
    V=sorted(set(x for x in P if x.bit_count()<3))
    for size in range(1,4):
        for B in combinations(V,size):
            if any(a&b for a,b in combinations(B,2)):continue
            Q=list(P)
            for x in B:Q.remove(x)
            yield tuple(sorted(Q+[x|t for x in B]+[t]*(3-size)))

def pattern(s):
    v=set(s)-{' '}
    return canonical([sum(1<<i for i,e in enumerate(s.split()) if x in e) for x in v],len(s.split()))

F=pattern("012 034 056 135 246")
K={pattern("134 235 367 468 479 589"),pattern("134 235 367 468 569 789")}
assert len(K)==2

def examine(P,m):
    U=(1<<m)-1
    @lru_cache(None)
    def tau(mask):
        if mask==0:return 0
        b=mask&-mask
        return 1+min(tau(mask&~p) for p in P if p&b)
    t=tau(U)
    if any(tau(U^b)>=t for b in bits(U)):return None
    L=[i for i,x in enumerate(P) if x.bit_count()==1]
    d2={i for i,x in enumerate(P) if x.bit_count()==2}
    assert all(tau(U^p)==t-1 for p in P)
    non=[(i,j) for i,j in combinations(range(len(P)),2) if tau(U&~(P[i]|P[j]))>t-2]
    cap=1 if non else 2
    assert not L or cap==1
    fs=[];ks=[]
    for n in (5,6):
        for B in combinations(bits(U),n):
            mask=sum(B)
            V=[p&mask for p in P if p&mask]
            if len(V)!=2*n-3:continue
            if n==5:
                if sorted(p.bit_count() for p in V)!=[2]*6+[3]:continue
            else:
                if sorted(p.bit_count() for p in V)!=[1,1]+[2]*5+[3,3]:continue
            tr={b:1<<i for i,b in enumerate(B)}
            code=canonical([sum(tr[b] for b in bits(x)) for x in V],n)
            if code==F:fs.append(mask)
            if code in K:ks.append({i for i in d2 if P[i]&mask==P[i]})
    k=min(mask.bit_count() for mask in range(U+1) if all(mask&e for e in fs))
    D=len(P)-m
    theta=20*t-5*len(P)-4*m-2*k
    if D:
        assert theta<=2*cap
        if k:assert theta<=3
        if theta==4:assert D<=2 and all(len(q)<=1 for q in ks)
        for mark in [()]+[q for q in non if not set(q)<=set(L)]:
            ignore=set(mark)|{i for i in d2 if any(x in L and P[x]&P[i] for x in mark)}
            j=max((len(q-ignore) for q in ks),default=0)
            # m <= 9. No two six-edge copies can be edge-disjoint.
            G=36*theta+12*D
            p=G-max(0,5*j-1)
            b=G-4*bool(j)
            # Perturbed weights multiplied by 40 to keep everything integral.
            g2=40*G+2*(3*t-m-k)
            p2=g2-(158+203*(j-1) if j else 0)
            b2=g2-158*bool(j)
            if cap==1:
                assert p<=84 and p2<=84*40
                if p>=71 or p2>=2820:
                    assert len(L)<=1 and (not mark or set(L)<=set(mark))
                if p>=71 and b>=76 and G>=96:assert j==5
                if p2>=2820 and b2>=3000 and g2>3360:assert j==5
            if not mark:
                if p>=136:assert G<=168
                if not k and p>=128:assert G<168
                if p2>=5140:assert g2<=6720
    else:
        assert theta<=7 if k==0 else theta<=5 if k==1 else theta<=4
        if k>=2 and theta==4:assert canonical(P,m)==pattern('012 034 056 135 246 147 257 367')
    return cap,k,len(ks)

def main(last=9):
    assert __debug__ and 1<=last<=9
    prev={(1,1,1)}
    proof={}
    for m in range(1,last+1):
        if m==1:families=prev
        else:
            families=set()
            candidates=set()
            for P in prev:candidates.update(children(P,m-1))
            for Q in candidates:
                if m==last and m>1 and any(n>1 and b.bit_count()==1 for b,n in Counter(Q).items()):continue
                families.add(canonical(Q,m))
        cnt=Counter()
        for P in families:
            ans=examine(P,m)
            if ans is None:continue
            cap,k,copies=ans
            cnt['blocks']+=1
            cnt['capacity1']+=cap==1
            cnt['with_F']+=bool(k)
            cnt['with_K']+=bool(copies)
        print(m,'representatives (last stage pruned)',len(families),dict(cnt),flush=True)
        proof[m]=cnt['blocks']
        prev=families
    print('PASS. Connected critical linear subcubic systems through',last,'edges:',sum(proof.values()))
if __name__=='__main__':main()
```

### verify757_v60.py

```python
"""Exact rational checks for the changes of weights in Draft 60.
Use ordinary Python 3.10 or newer. This does not check the induction."""
from fractions import Fraction as R
from itertools import product
from math import ceil
u=R(1,20)
a=720+3*u
b=168
c=156+u
r=72+u
C=R(84)
l=5+3*u/2
A=R('128.5')
D=R('119.49')
p=R('70.5')
def w(j):
 return 0 if j==0 else 4-u+l*(j-1)
def W(d):
 return l*d-(1+5*u/2)*ceil(R(d,5))
def gain(h,E,t,rho=0):
 return b*h+c*E-a*t+r*rho
def G(n,m,t,k=0):return -gain(n,m,t,k)
S=G(3,1,1)
F=G(7,5,3,1)
old=G(8,5,3)
T=G(10,7,4)
aug=G(2,2,1)
repl=G(7,6,3)
am=aug-w(5)
ac=aug-w(4)
R0=c-3*l
def main():
 assert __debug__ and S==60+2*u and F==132+3*u and old==36+4*u and T==108+5*u
 assert T-w(5)==C and repl==48+3*u and repl-w(5)==R('23.9')
 assert aug==72+u and am==R('47.8') and ac>R('52.87')
 assert [gain(2,3,1),gain(1,3,1),gain(1,4,1),gain(3,6,2)]==[84,-84,72+u,0]
 assert [gain(4,e,2) for e in [5,6,7]]==[12-u,168,324+u]
 assert R0>R('140.82')
 cost=[0]
 for i in range(1,100):
  cost.append(max(cost[i-j]+w(j) for j in range(1,min(i,5)+1)))
  assert cost[i]==W(i)
  assert W(i)<=i*w(5)/5
 assert -46+am+R0>84
 assert R('-1.4')+gain(2,5,1)-11*l>336
 assert R('-1.4')+gain(3,2,1)-2*l>84
 assert R('52.5')-2*l>42 and R('52.5')-3*l>37
 assert R('31.2')+ac>84 and 37+am>84
 assert 28+R0>168 and 28+2*R0>252 and 28+3*R0>420 and 28+4*R0>588
 assert D-2*(168+l)+a>390
 assert D-2*(168+l)-84+gain(1,2,0)-4*l>149
 assert D+S-w(4)-2*l-84>66 and D+S-w(4)>160
 assert D-repl+w(5)-2*l>85
 for q in (1,2,3):
  assert D-repl+c*q-l*(2+2*q)>84*(1+q)
 # Removal of K and addition of two arms.
 a54=[]
 for q in [2,3]:
  for d in range(q,4):
   for j,e in product(range(8),range(2)):
    v=D+gain(4,3+q,2)-2*w(5)-l*(3*q-d-2)+w(5-d)+R0*j+e*gain(1,1,0)
    assert v>({2:86,3:227}[q])
    if v<=84*(1+e+min(2*(j+q-2),j+q-1)):a54.append((q,d,j,e))
 assert set(a54)<={(2,2,1,0),(2,3,1,0),(3,3,0,0)}
 # One arm.
 v=D+gain(6,8,3)-w(4)-6*l+w(2)
 assert v>174
 a55=[]
 for j,i in product(range(10),range(3)):
  for x,y in product(range(j+2),repeat=2):
   if x+y<=j+1 and x+2*y<=j+3 and v+j*R0+168*i<=84*(1+x+2*y):
    a55.append((j,i,x,y))
 assert set(a55)<={(0,0,0,1),(1,0,1,1),(1,0,0,2),(2,0,1,2)}
 print('small cuts',a54,a55)
 assert p+84-6*l>R('123.9') and 75+84-6*w(1)>135
 assert p+gain(4,7,2)-14*l>R('323.4')
 s=R('62.1')
 for i,e in product(range(1,6),range(1,12)):
  if s+gain(4+i,3+e,2)-l*(3*e+2)<=84*e:assert (e,i)==(1,1)
 assert s+gain(5,4,2)>84 and s+gain(3,2,1)-w(5)-l>A and s-repl-3*l>R("-1.4")
 x=p+168-10*l
 assert x>R('187.7') and x+4*l>84+2*S and x+3*l-168>R('34.9')
 x=p+12-u-7*l
 assert x>R('46.9') and x+2*l-84>R('-27')
 assert x+6*l+2*am>172 and x+6*l+2*ac>183
 assert R('-27')+gain(2,4,1)-8*l>R('172.4')
 assert R('172.4')+7*l+am>252 and R('172.4')+6*l+ac>252
 assert 84-S-w(4)>R('4.7') and 84-S-w(1)>R('19.9')
 assert p+12-u-4*l>R('62.1') and s+repl-w(5)>84
 assert 84+12-u-5*l>R('70.5')
 x=A-84-5*l
 assert x>19 and x+R0>R('159.9') and x+2*R0>R('300.67')
 assert x+2*R0+6*l-252>78
 assert A-84+2*c-4*l>336
 assert A+72+u-168-5*l>7 and A+72+u-168+ac-l>79
 assert 84-S+ac>76 and 84-S-W(3)>9
 assert A-6*l>98 and A-6*l+R0+3*l>252 and A-3*l+am>161
 assert 84-w(5)==R('59.75') and 84-w(4)>64
 assert 84-repl-2*l>R('25.69') and 84-repl-2*l+R0>166
 assert 168-W(10)==R('119.5') and 168-10*w(1)==A
 assert 168-5*l+am>168 and 168-8*l-84>R('43.39') and 168-4*l-84>61
 assert -48-3*u+2*c-7*l>168
 assert 84-w(5)+gain(3,2,1)-w(5)-l>R('126.37')
 assert 84-w(5)+gain(4,7,2)-13*l>R('317.8')
 assert 252-W(15)>R('179.24') and 252-168-W(9)+am>88
 assert 252-168-W(11)>R('31.54') and 252-168-W(8)+am>93
 assert 96-u-W(12)>38 and 96-u+am+ac-W(6)>R('168.42')
 assert 96-u-S-W(9)>-8 and 96-u-84-W(10)>R('-36.6')
 assert 168-84-W(9)>R('40.5') and 168-84-W(8)>R('45.5')
 assert A+6*w(5)/5<168 and 2*c-168==R('144.1')
 assert R(a-b-c,a)-R(11,20)==R(7,288060)
 # Additional bounds recalculated for the parameter 1/20.
 assert u==R(1,20) and l==R('5.075') and ac==R('52.875')
 assert [w(i) for i in range(1,6)]==list(map(R,['3.95','9.025','14.1','19.175','24.25']))
 assert 28+gain(2,4,1)-3*l>252 and 33+gain(2,4,1)-4*l>252
 assert R('-1.4')+84-5*l>37 and 42+84-l+am>168
 assert 65+2*R0>336 and 65+3*R0>420 and 65+4*R0>588
 assert D-2*(168+l)+720>2*(336-R0)
 assert D-repl+c-4*l>206
 assert p-3*l>55 and 84+84-6*l>137
 assert p+gain(4,7,2)-14*l==R('323.5')
 assert R('323.5')+3*l>336
 assert s+gain(5,4,2)-5*l>R('60.6')
 assert p+gain(3,2,1)-w(5)-l==R('137.125')
 assert s+gain(3,2,1)-w(5)-l==R('128.725')
 assert s-repl-3*l+R0>139 and s-repl-3*l+2*R0>280
 three=p+168-10*l
 assert three==R('187.75') and three-old==R('151.55')
 assert three+2*l-168==R('29.9') and three+3*l-168==R('34.975')
 assert three+4*l-168==R('40.05') and three+5*l-168>45
 assert three+2*l-S>137 and p+168-S>178
 two=p+12-u-7*l
 assert two==R('46.925') and two+3*l-S>2
 assert -27+3*l+am>35 and -27+gain(2,5,1)-11*l>313
 assert R('172.4')+3*l+am>A+84
 assert two-R('31.2')>R('15.7')
 assert p+12-u-5*l==R('57.075') and p+12-u-4*l==R('62.15')
 assert 84+12-u-5*l==R('70.575') and s+repl-w(5)>84
 assert A-84-5*l+R0-R('31.2')>A
 assert A-84-5*l+2*R0-252>R('48.6')
 assert 84-5*l-R('31.2')>27
 assert A-6*l+R0>R('238.8') and 98-S+l>42
 assert 84-repl-2*l+2*R0>252 and 84-repl+c-l>168
 assert 168-6*l-84>R('53.5') and 168-4*l-84>R('63.6')
 assert 84-w(5)+gain(4,7,2)-9*l>336
 assert 252-W(9)>R('208.5') and 252-S-W(12)>134
 assert 96-u+2*ac-W(6)>173
 assert R(3)*w(5)/5==R('14.55') and c-R('14.55')==R('141.5')
 assert ((a-b-c)*20, (2*c-168)*20, (b+c)*20,a*20)==(7922,2882,6481,14403)
 print('critical margins',A-84+2*c-4*l-336,96-u+am+ac-W(6)-168)
 print('lower coefficient',(a-b-c)/a,'excess over 11/20',R(7,288060))
 print('PASS. Arithmetic only.')
if __name__=='__main__':main()
```

### verify757_v61.py

```python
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
```
