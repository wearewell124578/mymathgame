"""Exact verification of the finite statements in Erdos757_v23.md.
Run python check757_v23.py with Python 3.10+ and assertions enabled.
No optimizer and no numerical library are used.
"""
from fractions import Fraction as Q
from itertools import combinations as C, product, permutations, combinations_with_replacement
from pathlib import Path
from math import gcd
from collections import Counter
import json

if not __debug__:raise SystemExit("Use Python without -O")
ROOT=Path(__file__).resolve().parent
def read_file(name):
    return json.loads((ROOT/name).read_text(encoding="ascii"))

def equations(k,tr=2):
    # Probability rays. The sum of a ray is rescaled to 9.
    n=1<<k
    a=[tuple((s>>i&1) for s in range(n)) for i in range(k)]
    eq=[tuple(9*x-4 for x in row) for row in a]
    iq=[]
    for i,j in C(range(k),2):
        b=tuple(x*y for x,y in zip(a[i],a[j]))
        iq.append(tuple(9*x-1 for x in b))
        iq.append(tuple(3-9*x for x in b))
    for I in C(range(k),3):
        counts=[sum(a[i][s] for i in I) for s in range(n)]
        iq.extend((tuple(9*(x>=2)-2 for x in counts),
                   tuple(3-9*(x==0) for x in counts),
                   tuple(int(2*tr)-18*(x==3) for x in counts)))
    return eq,iq

def vertices(k,tr=2):
    # Every ray comes with its support in the nonnegative variables:
    # original atom masses and the slacks of all inequalities inserted so far.
    n=1<<k
    rays={tuple(int(j==i) for i in range(n)):1<<j for j in range(n)}
    eq,iq=equations(k,tr)
    for num,row in enumerate(eq+iq):
        upper=[];lower=[];zero=[]
        for x,mask in rays.items():
            h=sum(u*v for u,v in zip(row,x))
            if h==0:zero.append((x,mask))
            elif h>0:upper.append((x,mask,h))
            else:lower.append((x,mask,h))
        masks=list(rays.values())
        full=(1<<len(masks))-1
        absent=[full^sum(1<<j for j,m in enumerate(masks) if m>>i&1)
                for i in range(max(masks).bit_length())]
        def adjacent(support):
            # Intersect the lists of rays zero on every coordinate outside support.
            survivors=full
            for i,g in enumerate(absent):
                if not support>>i&1:
                    survivors&=g
                    if survivors.bit_count()==2:return True
            return survivors.bit_count()==2
        new=dict(zero)
        if num>=len(eq):
            slack=1<<(n+num-len(eq))
            new.update((x,b|slack) for x,b,h in upper)
        for x,b,g in upper:
            for y,c,h in lower:
                if (b|c).bit_count()>num+2:continue
                if adjacent(b|c):
                    z=[g*j-h*i for i,j in zip(x,y)]
                    d=gcd(*z)
                    new[tuple(t//d for t in z)]=b|c
        rays=new
    return sorted(rays)

def bit(i):return 1<<i
def mask(T):return sum(map(bit,T))
def perm(p,a):
    return tuple(p[sum(bit(a[i]) for i in range(len(a)) if t>>i&1)] for t in range(len(p)))
def check_L(d,rows,p,k,edges,tr=2):
    # Numerators are stored in mass-nine units. No floating arithmetic.
    assert type(d)==int and d>0 and len(p)==1<<k and min(p)>=0 and sum(p)>0
    assert all(type(x)==int for x in p)
    sig=[0]*len(p)
    assert len(set(t for t,v in rows))==len(rows)
    for t,v in rows:
        assert type(t)==type(v)==int and 0<=t<1<<(k+5) and v>0
        sig[t%len(p)]+=v
        assert all(t&h for h in edges)
    assert all(a*sum(p)==9*d*b for a,b in zip(sig,p))
    points=range(k+5)
    for i in points:
        assert sum(v for t,v in rows if t&bit(i))==4*d
    for J in C(points,2):
        h=mask(J)
        assert d<=sum(v for t,v in rows if t&h==h)<=3*d
    for J in C(points,3):
        h=mask(J);z=[0]*4
        for t,v in rows:z[(t&h).bit_count()]+=v
        assert z[0]<=3*d and 2*z[3]<=int(2*tr)*d and z[2]+z[3]>=2*d

BASE=tuple({3:3,4:2,8:2,13:1,14:1}.get(i,0) for i in range(16))
G9=[(0,4,6),(1,4,7),(2,5,6),(3,5,7),(6,7,8)]
E9=set(map(mask,G9))
K4=[(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)]
def canon(p):return min(perm(p,a) for a in K4)
def check_symmetries():
    ok=[]
    for a in permutations(range(4)):
        for b in permutations(range(4,9)):
            p=a+b
            if {mask(p[j] for j in e) for e in G9}==E9:
                ok.append(a);break
    assert set(ok)==set(K4)

def lhs(name,t,fix,sym):
    # Return coefficients (function of the atom, upper bound).
    old=t%16
    if name.startswith("old "):
        h=int(name[4:]);assert 0<=h<16 and BASE[h]>0
        return -int(old==h),-BASE[h]
    body,op=name[:-1],name[-1]
    if op in ('+','-'):
        a=1 if op=='+' else -1
        if body=='T':return a,9*a
        if body.startswith('s'):
            assert sym
            i=int(body[1:]);assert 0<=i<4
            return a*(int(old==4+i)-int(old==8+i)),0
        if len(body)==1:
            i=int(body);assert i<9
            return a*(t>>i&1),4*a
        i,j=map(int,body);assert fix==2 and 0<=i<j<4
        h=bit(i)|bit(j)
        return a*int(t&h==h),a*sum(v for s,v in enumerate(BASE) if s&h==h)
    J=list(map(int,body));assert len(set(J))==len(J) and max(J)<9
    k=(t&mask(J)).bit_count()
    if op in ('<','>'):
        assert len(J)==2
        return (int(k==2),3) if op=='<' else (-int(k==2),-1)
    assert len(J)==3 and op in ('A','m')
    return (int(k==3),2) if op=='A' else (-int(k>=2),-2)

def lower(fix,edge,sym,D,dual,bound):
    assert type(D)==int and D>0
    terms=Counter()
    for label,weight in dual:
        assert type(weight)==int and weight>0
        terms[label]+=weight
    for i in range(16):assert terms['old '+str(i)]<=D
    count=0
    for t in range(512):
        if not all(t&e for e in E9) or edge and not t&13:continue
        count+=1
        assert sum(u*lhs(g,t,fix,sym)[0] for g,u in terms.items())>=0
    assert count
    cost=sum(u*lhs(g,0,fix,sym)[1] for g,u in terms.items())
    assert -Q(cost,9*D)==bound

def repairs(vert=vertices):
    check_symmetries()
    ds,Z=read_file("repair23.json")
    polys=set(vert(4))
    assert len(polys)==1899 and BASE in polys
    canonical={canon(p) for p in polys}
    assert len(canonical)==555
    failures={p for p in polys if canon(p)==BASE}
    assert len(failures)==2 and BASE in failures
    need=canonical-{BASE}
    bounds={(1,0,0):Q(5,342),(2,0,0):Q(1,33),(1,1,0):Q(2,135),
            (2,1,0):Q(2,51),(1,1,1):Q(4,261)}
    for fix,edge,sym,p,D,dual in ds:
        b=bounds.pop((fix,edge,sym))
        lower(fix,edge,sym,D,dual,b)
        assert all(type(v)==int and v>=0 for v in p)
        assert Q(sum(abs(9*u-v*sum(p)) for u,v in zip(p,BASE)),18*sum(p))==b
        if edge:assert all(s&13 or not v for s,v in enumerate(p))
        if fix==2:
            for i,j in C(range(4),2):
                h=bit(i)|bit(j)
                assert sum(9*v-u*sum(p) for s,(v,u) in enumerate(zip(p,BASE)) if s&h==h)==0
        if sym:assert tuple(p)==perm(p,(0,1,3,2))
        if edge and fix==1 and not sym:need.add(canon(p))
        else:need.update(canon(perm(p,a)) for a in permutations(range(4)))
        print("sharp TV",fix,edge,sym,b)
    assert not bounds and len(Z)==len(need)==567
    for p,d,rows in Z:
        need.remove(tuple(p))
        check_L(d,rows,p,4,E9)
    assert not need
    print("old laws",len(polys),"exceptional",len(failures),"tables",len(Z),flush=True)

# Ten maximal shapes, all proper edge-label identifications allowed.
# Star format ('*',a0,a1,a2,a3). For two rows use -1 for a missing spoke.
def shape(s,k):
    H={(k+2,k+3,k+4)}
    if s[0]=='*':
        assert s==('*',0,1,2,3)
        H.update((i,k,k+1+i) for i in range(4))
    else:
        H.update((a,k+i//3,k+2+i%3) for i,a in enumerate(s) if a>=0)
    return {mask(e) for e in H}

def rename(s):
    lab={}
    return tuple(-1 if a==-1 else lab.setdefault(a,len(lab)) for a in s)

def canonG(s):
    return min(rename([s[3*(i^t)+u] for i in range(2) for u in order])
               for order in permutations(range(3)) for t in (0,1))
def shape_set():
    forms={('*',0,1,2,3)}
    for J in C(range(6),4):
        for labels in product(range(4),repeat=4):
            a=[-1]*6
            for i,v in zip(J,labels):a[i]=v
            if any(a[i]==a[j] and (i//3==j//3 or i%3==j%3) for i,j in C(J,2)):continue
            forms.add(canonG(a))
    return forms

def autos(k,H):
    g=[]
    for a in permutations(range(k)):
        for b in permutations(range(k,k+2)):
            for c in permutations(range(k+2,k+5)):
                f=a+b+c
                if H=={sum(bit(f[i]) for i in range(k+5) if h&bit(i)) for h in H}:
                    g.append(a)
    return set(g)

def extend(vert=vertices):
    tr=Q(5,2)
    Ps={k:set(vert(k,tr)) for k in (2,3,4)}
    print("relaxed vertices",{k:len(p) for k,p in Ps.items()},flush=True)
    need=shape_set()
    assert len(need)==10
    total=0
    for s,tables in read_file("five23.json"):
        s=tuple(s);need.remove(s)
        k=max(i for i in s if type(i)==int)+1
        H=shape(s,k)
        actions=autos(k,H);pending=Ps[k].copy()
        for p,d,rows in tables:
            p=tuple(p)
            assert p in pending
            pending.difference_update(perm(p,a) for a in actions)
            check_L(d,rows,p,k,H,tr)
        assert not pending,(s,len(pending))
        total+=len(tables)
        print("pattern",s,"tables",len(tables),flush=True)
    assert not need
    print("transfer tables",total,flush=True)

def ap(V):
    n=len(V)
    assert len(set(V))==n
    pairs={V[i]+V[j]:(i,j) for i,j in C(range(n),2)}
    assert len(pairs)==n*(n-1)//2
    F={mask([i,*pairs[2*x]]) for i,x in enumerate(V) if 2*x in pairs}
    assert all((a&b).bit_count()<=1 for a,b in C(F,2))
    return F

def check_small(rows,k,tr=2):
    assert sum(v for t,v in rows)==9
    eq,iq=equations(k,tr)
    assert all(sum(v*f[t] for t,v in rows)==0 for f in eq)
    assert all(sum(v*f[t] for t,v in rows)>=0 for f in iq)

def examples():
    assert ap([3,-30,-6,24,4,10,2,38,74])==E9
    assert ap([0,-14,46,23,-63,29,63,35,91])==E9|{13}
    assert all(not v or i&13 for i,v in enumerate(BASE))
    check_small(list(enumerate(BASE)),4)
    X=[0,24,-3,15,-26,7,-7,-13,-1]
    assert [x%3 for x in X]==[0]*4+[1]*2+[2]*3
    H=shape((-1,0,1,0,2,3),4)
    assert ap(X)==H
    p=[(0,1),(3,2),(4,2),(8,1),(9,1),(14,1),(15,1)]
    check_small(p,4)
    costs=[min(t.bit_count() for t in range(32)
             if all((s+16*t)&e for e in H)) for s,u in p]
    assert costs==[3,2,3,3,2,2,1] and sum(v*c for (_,v),c in zip(p,costs))==21
    print('five spokes cost 21 > 20')
    A=[4,1,1,2];B=[0,1,1,0]
    joint=[(1+2*i+8*j,Q(A[i]*A[j],16)) for i,j in product(range(4),repeat=2)]
    joint+=[(2*i+8*j,Q(5*B[i]*B[j],4)) for i,j in product(range(4),repeat=2)]
    assert all(not v or (t&7 and t&25) for t,v in joint)
    check_small(joint,5)
    base=[4,0,8,9,14,7]
    assert ap(base)=={mask(J) for J in [(0,1,2),(0,3,4),(1,4,5),(2,3,5)]}
    residues=list(combinations_with_replacement((0,1,2,4),2))
    assert {(a,b) for a,b in C(residues,2) if (sum(a)-sum(b))%7==0}=={
      ((0,2*i%7),(i,i)) for i in [1,2,4]}
    V=base.copy();F=ap(V);M=[0,1,2]
    for s in range(41):
        assert Counter(x%3 for x in V)==Counter({j:s+2 for j in range(3)})
        assert len(F)==len(V)-2
        if s in (0,1,2,3,10,40):assert ap(V)==F
        Y=[sum((4,2,1)[j]*V[M[(i+j)%3]] for j in range(3)) for i in range(3)]
        assert Y[0]%7
        N=list(range(len(V),len(V)+3))
        F.update(mask([M[i],N[i],N[(i+1)%3]]) for i in range(3))
        M=N
        V=[7*x for x in V]+Y
    print('triangle chain through 40 layers OK')

def tiles():
    Z=read_file('tiles22.json')
    assert len(Z)==15
    for i,(j,X,tabs) in enumerate(Z):
        assert i==j and len(tabs)==2
        if i>=2:X=X[9:]+X[:9]
        F=ap(X);assert len(F)==9
        for p,(D,*data) in zip(((2,3,3,1),(4,1,1,3)),tabs):
            rows=[(s+4*t,Q(v,D)) for s,t,v in data]
            assert all(0<=t<2048 and v>0 and all(t&e for e in F) for t,v in rows)
            assert [sum(v for t,v in rows if t%4==i) for i in range(4)]==list(p)
            check_small(rows,11)
    assert Z[0][1]==[143,0,226,166,124,162,62,106,114,98,134]
    X=Z[0][1];G=ap(X);Y=X[2:]
    assert all(e&3!=3 for e in G)
    assert len({x%143 for x in [0]+Y})==10
    assert [(x,y) for x in Y for y in Y if x<=y and (x+y)%143==0]==[(124,162)]
    assert {(x+y-z)//143 for x,y,z in product(Y,repeat=3) if (x+y-z)%143==0}=={0,2}
    for t in range(16):
        assert min(s.bit_count() for s in range(t,2048,16)
                   if all(s&e for e in G))==4+int(bool(t&3))+int((t&12)==12)
    print("tile tables",2*len(Z))

def local_swap():
    # Seven-point obstruction.
    count=Counter()
    for r in product((-2,1,4),repeat=3):
        for t in range(3):
            if r.count(-2)>1 or r[1]==4 or r[t]==1:continue
            den=sum(r)-3*r[t];assert den!=0
            z=Q(3*r[t]*(t-1)+r[0]-r[2],den)
            A=(z-1,z,z+1);B=[0,*A]+[c*d/2 for c,d in zip(A,r)]
            if len(set(B))<7:count['point']+=1
            else:
                assert len({x+y for x,y in C(B,2)})<21
                count['sum']+=1
    assert count=={'point':10,'sum':8}
    def grids(t):
        if len(t)==6:yield tuple(t);return
        for i in range(-1,max(t,default=-1)+2):
            if i>=0 and any(z==i and (j//3==len(t)//3 or j%3==len(t)%3) for j,z in enumerate(t)):continue
            yield from grids(t+[i])
    seen=set()
    for t in grids([]):
        value=5
        E=[(i//3,i%3+2,z+5) for i,z in enumerate(t) if z>=0]
        for s in range(32):
            if s&28==28:continue
            used={z for a,b,z in E if s>>a&s>>b&1}
            value=min(value,25+5*len(used)-9*s.bit_count())
        if value<1:continue
        F=[set(e) for e in E]+[{2,3,4}]
        if any(u not in (a|b) and sum(u in e and bool(e&a) and bool(e&b) for e in F)>=3
               for a,b in C(F,2) if not a&b for u in range(11)):continue
        r=len(E);d=len({z for a,b,z in E})
        assert r in [5,6] and d>=r-1
        if r==5:
            j=t.index(-1)
            assert t.count(t[(j+3)%6])==1 and value<=3
        if r==6 and d==5:assert value<=4
        seen.add((r,d))
    assert seen=={(5,4),(5,5),(6,5),(6,6)}
    print("local swap signatures",sorted(seen))
    X=[0,15,51,3,7,13,32,14,23]
    assert [x%3 for x in X]==[0]*4+[1,1,2,2,2]
    H=shape((-1,0,1,2,1,3),4)
    assert ap(X)==H
    p=[(0,3),(3,3),(5,1),(6,3),(8,3),(10,1),(13,3),(15,1)]
    check_small([(s,Q(v,2)) for s,v in p],4)
    costs=[min(t.bit_count() for t in range(32) if all((s+16*t)&e for e in H)) for s,v in p]
    assert costs==[3,2,2,2,3,2,2,1] and sum(v*c for (s,v),c in zip(p,costs))==41
    print('five spokes, repeated label on two full columns: 41/2 > 20')

def main():
    local_swap()
    repairs()
    extend()
    examples()
    tiles()
    print("ALL V23 CHECKS PASSED")

if __name__=='__main__':main()
