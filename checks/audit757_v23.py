"""Independent census of the v23 input polytopes and primal mass tables.
The five dual lower bounds and real-coordinate examples are in check757_v23.py.
Standard library, exact integers only.
"""
from itertools import permutations
from collections import defaultdict
import json
from pathlib import Path
from math import gcd,lcm
from itertools import combinations as choose, product
if not __debug__:raise SystemExit("Run without -O")
def load(name):
    return json.loads(Path(__file__).with_name(name+'.json').read_text(encoding='ascii'))
def generators(k,cap):
    n=1<<k
    def coeff(indices,test,bound,sign):
        mask=sum(2**v for v in indices)
        return [sign*(18*int(test((s&mask).bit_count()))-bound) for s in range(n)]
    eq=[coeff([i],bool,8,1) for i in reversed(range(k))]
    iq=[]
    for T in choose(range(k),3):
        iq.extend([coeff(T,lambda j:j==3,cap,-1),coeff(T,lambda j:j==0,6,-1),
                   coeff(T,lambda j:j>=2,4,1)])
    for i,j in reversed(list(choose(range(k),2))):
        for sign,limit in [(1,2),(-1,6)]:iq.append(coeff([i,j],lambda c:c==2,limit,sign))
    # Record only the active (zero) inequalities of each ray.
    rays={tuple(int(i==j) for i in range(n)):((1<<n)-1)^(1<<j) for j in range(n)}
    for step,row in enumerate(eq+iq):
        eqstep=step<k
        flag=0 if eqstep else 1<<(n+step-k)
        new={}
        P=[];N=[]
        for x,active in rays.items():
            h=sum(t*w for t,w in zip(x,row))
            if h==0:new[x]=active|flag
            elif h>0:
                P.append((x,h,active))
                if not eqstep:new[x]=active
            else:N.append((x,-h,active))
        incidence=[sum(1<<j for j,z in enumerate(rays.values()) if z>>i&1)
                   for i in range(max(rays.values()).bit_length())]
        full=(1<<len(rays))-1
        for x,s,a in P:
            for y,t,b in N:
                common=a&b
                if common.bit_count()<n-min(step,k)-2:continue
                rem=common
                bits=full
                while rem and bits.bit_count()>2:
                    bit=rem&-rem
                    bits&=incidence[bit.bit_length()-1]
                    rem^=bit
                if bits.bit_count()!=2:continue
                z=[t*u+s*v for u,v in zip(x,y)]
                d=gcd(*z)
                new[tuple(j//d for j in z)]=common|flag
        rays=new
    return set(rays)

def acts(P,r):
    return tuple(P[sum(2**j for i,j in enumerate(r) if s>>i&1)] for s in range(len(P)))
def primal(T,n,E,cap):
    p,D,rows=T
    assert type(D)==int and D>0 and min(p)>=0
    mass=[0]*len(p)
    hit=defaultdict(int)
    for t,u in rows:
        assert 0<=t<2**n and u>0 and type(u)==int
        mass[t%len(p)]+=u
        S=[i for i in range(n) if t>>i&1]
        assert all(any(i in S for i in e) for e in E)
        for j in range(1,4):
            for I in choose(S,j):hit[I]+=u
    assert sum(mass)==9*D and all(y*sum(p)==9*x*D for x,y in zip(p,mass))
    for i in range(n):assert hit[i,]==4*D
    for I in choose(range(n),2):assert D<=hit[I]<=3*D
    for I in choose(range(n),3):
        a=sum(hit[J] for J in choose(I,2));u=hit[I]
        assert 2*u<=cap*D and a-2*u>=2*D and a-u<=6*D

def canonical(s):
    if s[0]=='*':return s
    def label(r):
        z={-1:-1}
        return tuple(z.setdefault(i,len(z)-1) for i in r)
    return min(label([s[t*3+i] for t in row for i in col])
               for row in ((0,1),(1,0)) for col in permutations(range(3)))
def requirements():
    out={('*',0,1,2,3)}
    for s in product(range(-1,4),repeat=6):
        if s.count(-1)!=2:continue
        if any(x==y and x>=0 for x,y in zip(s[:3],s[3:])):continue
        if any(x==y and x>=0 for r in (s[:3],s[3:]) for x,y in choose(r,2)):continue
        out.add(canonical(s))
    return out
def action(s,k):
    if s[0]=='*':
        return [(0,*r) for r in permutations([1,2,3])]
    orbit={tuple(s[t*3+i] for t in row for i in col)
           for row in ((0,1),(1,0)) for col in permutations(range(3))}
    return [p for p in permutations(range(k)) if tuple(p[i] if i>=0 else -1 for i in s) in orbit]

def main():
    relaxed={k:generators(k,5) for k in (2,3,4)}
    strict=generators(4,4)
    print('alternate order',list(map(len,relaxed.values())),len(strict),flush=True)
    assert [len(q) for q in relaxed.values()]==[2,31,3823] and len(strict)==1899
    missing=requirements()
    count=0
    for s,tabs in load('five23'):
        s=tuple(s)
        missing.remove(canonical(s))
        if s[0]=='*':
            k=4
            E=[(i,4,5+i) for i in range(4)]
        else:
            k=max(s)+1
            E=[(a,k+r,k+2+c) for r in (0,1) for c,a in enumerate(s[3*r:3*r+3]) if a>=0]
        E.append((k+2,k+3,k+4))
        need=relaxed[k].copy()
        perms=action(s,k)
        for T in tabs:
            p=T[0];assert tuple(p) in need
            need.difference_update(acts(p,r) for r in perms)
            primal(T,k+5,E,5);count+=1
        assert not need
    assert count==6007 and not missing
    print('five-point primal audit',count,flush=True)
    ds,Z=load('repair23')
    bad=(0,0,0,3,2,0,0,0,2,0,0,0,0,1,1,0)
    need=strict.copy()
    perms=[(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)]
    E=[(0,4,6),(1,4,7),(2,5,6),(3,5,7),(6,7,8)]
    for u,h,s,p,_,_ in ds:
        need.update(acts(p,r) for r in (perms if h and u==1 and not s else permutations(range(4))))
    for T in Z:
        assert tuple(T[0]) in need
        need.difference_update(acts(T[0],r) for r in perms)
        primal(T,9,E,4)
    assert need=={acts(bad,r) for r in perms} and len(need)==2
    print('repair primal audit',len(Z),flush=True)
    a=0
    for i,V,tabs in load('tiles22'):
        if i>=2:V=V[9:]+V[:9]
        E=[t for t in choose(range(11),3) if any(3*V[j]==sum(V[k] for k in t) for j in t)]
        assert len(E)==9
        for p,(D,*data) in zip([[2,3,3,1],[4,1,1,3]],tabs):
            primal([p,D,[(s+4*t,u) for s,t,u in data]],11,E,4)
            a+=1
    assert a==30
    print('tile primal audit',a)
    print('V23 ALTERNATE AUDIT PASSED')
if __name__=='__main__':main()
