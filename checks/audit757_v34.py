"""Exact flag audit of the five-colour calculation. Independent of the direct table implementation."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement as comb
from functools import cache

def trial_setup():
    q=F(50,243)
    def proposal(old_on,pivotal):
        mass=F(0)
        for current in ([0] if old_on else [1,2]):
            for bits in product(range(2),repeat=5):
                trials=(pivotal,)+bits
                count=[sum(trials[i:i+2]) for i in (0,2,4)]
                if count[current] or not max(count):continue
                winners=[i for i,j in enumerate(count) if j==max(count)]
                if old_on or 0 in winners:
                    weight=q**sum(bits)*(1-q)**bits.count(0)
                    mass+=weight if old_on else weight/len(winners)
        return mass/(1 if old_on else 2)
    return proposal(False,1),proposal(True,0)
q=F(50,243)
trigger,drop=trial_setup()
p=F(5,17)
r={'S':p,'P':F(2,7),'I':F(1),'O':F(0),'K':F(0),'i':F(0),'s':p*(1-q),'j':1-q}
risk={'S':drop,'P':F(1),'I':(1-q)**2,'O':F(0),'K':F(0),'i':F(0),'s':F(1),'j':F(1)}
def cost(n,cap,expenses):
    return (expenses-F(4*n,9))/cap+F(5,54)
fee={'O':cost(7,12,F(7,3)),'K':cost(8,9,3)+F(1,864),'S':cost(3,6,1),'I':cost(1,3,(1-(1-q)**3)/3),'i':cost(1,3,F(4,9)-F(1,6))}
fee.update(P=(9*cost(5,9,F(5,3)-F(2,3)*r['P']*(1-4*q))-fee['O'])/8,s=fee['S']-F(1,35),j=fee['I']-F(1,19))
top={v:F(0) for v in fee}
top.update(K=F(1,16),i=F(1,6))
pp=F(3,7)/10
@cache
def arm_event(label,marks):
    marked=[u for u,bit in zip(label,marks) if bit]
    probability=F(2**marks.count(0),9)
    if marked:
        if len(marked)==1:
            joint=r[marked[0]]
            loss=joint if marked[0] in 'sj' else F(0)
        else:
            a,b=marked
            joint=pp if a==b=='P' else r[a]*r[b]
            loss=joint*min(risk[a],risk[b])
        return probability,loss,1-joint
    a,b=label
    added=1-(1-top[a])*(1-top[b])
    from_S=trigger*(1-(1-p)**label.count('S'))
    return probability,added,added+(1-added)*from_S
@cache
def positive(arm):
    return [arm_event(arm,bits) for bits in ((0,1),(1,0),(1,1))]
@cache
def positive_pair(x,t):
    val=F(0)
    for u,_,w in positive(x):
        for v,_,z in positive(t):
            if 'II' in (x,t):
                val+=u*v*F(14,125)*(w+z)
            elif 'P' in x and 'P' in t:
                val+=u*v*(w+z-1)
            else:
                val+=u*v*w*z
    if 'P' in x and 'P' in t:
        singles=lambda e:sum(m for (m,_,a) in positive(e) if a==1-r['P'] and m==F(2,9))
        val=max(0,val+pp*singles(x)*singles(t))
    return val
@cache
def positive_single(x):
    return sum(u*w for u,_,w in positive(x))
@cache
def positive_loss(x):
    return sum(u*w for u,w,_ in positive(x))
@cache
def value(arms):
    total=F(5,9)**3
    one=F(1)
    for j,e in enumerate(arms):
        x,t=arms[j-1],arms[j-2]
        total-=F(5,9)**2*positive_loss(e)
        w,boost,rescue=arm_event(e,(0,0))
        total+=w*rescue*positive_pair(x,t)
        wx,bx,_=arm_event(x,(0,0))
        wt,bt,_=arm_event(t,(0,0))
        total+=wx*wt*bx*bt*positive_single(e)
        one*=w*boost
    return total+one-sum(fee[j] for arm in arms for j in arm)

def check_good():
    arms=[''.join(x) for x in comb('IKOPSisj',2)]
    vals=[(value(ar),ar) for ar in comb(arms,3)]
    eps=F(7,1458)
    assert len(vals)==8436 and min(vals)[0]==eps
    bounds=[]
    for diff,ar in vals:
        cost=sum(fee[z] for x in ar for z in x)
        if cost+eps<=0:continue
        for i,e in enumerate(ar):
            if 'O' not in e:continue
            f,g=ar[i-1],ar[i-2]
            upper=0
            for m,n in product((0,1),repeat=2):
                weight=F((4+m)*(4+n),81)
                if m and n:u=1
                elif m or n:
                    t=g if m else f
                    B=arm_event(t,(0,0))[1]
                    u=B+(1-B)*t.count('S')*p*trigger
                else:u=arm_event(f,(0,0))[1]*arm_event(g,(0,0))[1]
                upper+=weight*u
            bounds.append(upper*(cost+eps)/(cost+diff))
    assert len(bounds)==5185 and max(bounds)<F(4,9)
    print('G via flags:',len(vals),min(vals),max(bounds))

from itertools import combinations,permutations
from math import prod
from collections import Counter
def atoms(k):
    # Enumerate basic feasible solutions from supports, independently
    # of any pre-stated list of optimal couplings.
    found=set()
    for n in range(1,k+2):
        for support in combinations(range(1<<k),n):
            a=[[F(1)]*(n+1)]+[[F((s>>i)&1) for s in support]+[F(1,3)] for i in range(k)]
            for c in range(n):
                piv=next((i for i in range(c,k+1) if a[i][c]),None)
                if piv is None:break
                a[c],a[piv]=a[piv],a[c]
                a[c]=[x/a[c][c] for x in a[c]]
                for i in range(k+1):
                    if i!=c:
                        a[i]=[x-a[i][c]*y for x,y in zip(a[i],a[c])]
            else:
                if any(row[-1] for row in a[n:]) or any(row[-1]<0 for row in a[:n]):continue
                found.add(tuple((s,a[i][-1]) for i,s in enumerate(support) if a[i][-1]))
    return sorted(found)
atoms_by_k={k:atoms(k) for k in range(1,4)}
assert [len(x) for x in atoms_by_k.values()]==[1,2,6]
labels='01234567'
h_edges=list(map(set,'015 236 024 134 567'.split()))
kw=dict(zip('125 035 235 016 126 036 245 345 046 146 456 127 037'.split(),
             (3,3,4,4,3,3,5,5,5,5,10,15,15)))
s=(1-p*(1-q))/3
prices=dict(K=fee['K'],C=fee['K'],O=fee['O'],S=fee['S'],J=0,X=F(1,108))
@cache
def rows(block):
    kind=block[0]
    x=tuple(map(int,block[1:]))
    if kind in 'SJX':
        u=dict(S=s,J=q/3,X=F(1,6))[kind]
        return [((0,u.denominator-u.numerator*len(x)),)+tuple((1<<i,u.numerator) for i in x)]
    if kind=='O':
        idx=sorted(set(x))
        ans=[]
        for atom in atoms_by_k[len(idx)]:
            row=[]
            for mask,b in atom:
                hit=sum(1<<i for j,i in enumerate(idx) if mask>>j&1)
                assert (6*b).denominator==1
                row.append((hit,int(6*b)))
            ans.append(tuple(row))
        return ans
    answer=set()
    for pts in permutations(labels,len(x)):
        if ('4' in pts)!=(kind=='C'):continue
        groups={i:{v for v,j in zip(pts,x) if i==j} for i in x}
        if any(len(g)==2 and any(g<=e for e in h_edges) for g in groups.values()):continue
        row=Counter()
        for cover,mass in kw.items():
            hit=sum(1<<i for i,g in groups.items() if g.intersection(cover))
            row[hit]+=mass
        answer.add(tuple(sorted(row.items())))
    assert answer
    return sorted(answer)

@cache
def mix(parts):
    if not parts:return [((0,1),)]
    ans=set()
    for prior in mix(parts[:-1]):
        for row in rows(parts[-1]):
            weights=Counter()
            for i,a in prior:
                for j,b in row:
                    weights[i|j]+=a*b
            ans.add(tuple(sorted(weights.items())))
    return sorted(ans)
def least(parts):
    vals=mix(parts)
    return F(min(dict(d).get(7,0) for d in vals),sum(v for _,v in vals[0]))
def partitions(xs=()):
    if len(xs)==6:
        yield tuple(''.join(str(j//2) for j,i in enumerate(xs) if i==a) for a in range(max(xs)+1))
        return
    for a in range(max(xs,default=-1)+2):
        yield from partitions(xs+(a,))
def named(parts):
    return '.'.join(parts)
def all_cases():
    abc=list(permutations('012'))
    seen=set()
    for pattern in set(tuple(sorted(h)) for h in partitions()):
        def kinds(g):
            return 'OKC'+('S' if len(set(g))==len(g) else '')+('JX' if len(g)==1 else '')
        for t in product(*(kinds(g) for g in pattern)):
            if sum(i in 'JX' for i in t)>=2:continue
            if t==('S','S') or len(t)==1 and t[0] in 'KC':continue
            group=min(tuple(sorted(i+''.join(sorted(perm[int(c)] for c in g))
                             for i,g in zip(t,pattern))) for perm in abc)
            seen.add(group)
    return seen

def check_bad():
    budget=F(14,81)
    exc={}
    tail=[]
    b=all_cases()
    for parts in sorted(b):
        bill=sum((len(t)-1)*prices[t[0]]-F(t.startswith('C'),96) for t in parts)
        prob=least(parts)
        if bill-prob>budget:
            exc[named(parts)]=bill
        if any(t[0]=='X' for t in parts) and any(t[0]=='O' and len(t)==2 for t in parts):
            tail.append(bill-least(tuple(t for t in parts if t[0]!='X')))
    assert len(b)==3754 and len(tail)==498 and max(tail)<=budget
    assert len(exc)==14
    print('B via OR convolution:',len(b),'blind:',len(tail),'exceptions',len(exc))
    h=1-p*(1-q)
    for key,bill in exc.items():
        if 'O' in key:
            m=max(len(t)-1 for t in key.split('.') if t.startswith('O'))
            assert bill-m*F(1,108)<=budget
            prob=(1-p+p*F(18,25))/36
        elif key.startswith('K'):
            assert key in {'K0012.S12','K012.S012'}
            prob=(1-p+p*F(18,25))/(30 if key.startswith('K00') else 24)
        elif key.startswith('J'):
            assert key=='J0.S012.S12'
            prob=2*(h/3)**2*(1-(1-q)*F(71,81))/3
        else:
            assert key in {'S01.S02.S12','S0.S012.S12'}
            prob=2*((h/3)**3+3*(h/3)**2*p*(F(63,100)-q)/3)
        assert bill-prob<=budget
    print('special cases:',sorted(exc))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions')
    check_good()
    check_bad()
    print('AUDIT PASS')
