"""Second audit of the v22 certificates. This script imports no other v22 script.
Only integer arithmetic is used. Vertices are cut in a different order.
The minimum-over-events tests use the dual inequality with a rational threshold.
"""
import json
from pathlib import Path
from math import gcd,lcm
from itertools import combinations as choose, product
if not __debug__:raise SystemExit("Run without -O")
def load(name):
    return json.loads(Path(__file__).with_name(name+'.json').read_text(encoding='ascii'))
def generators(k):
    n=1<<k
    def coeff(indices,test,bound,sign):
        mask=sum(2**v for v in indices)
        return [sign*(9*int(test((s&mask).bit_count()))-bound) for s in range(n)]
    eq=[coeff([i],bool,4,1) for i in reversed(range(k))]
    iq=[]
    for T in choose(range(k),3):
        iq.extend([coeff(T,lambda j:j==3,2,-1),coeff(T,lambda j:j==0,3,-1),
                   coeff(T,lambda j:j>=2,2,1)])
    for i,j in reversed(list(choose(range(k),2))):
        for sign,limit in [(1,1),(-1,3)]:iq.append(coeff([i,j],lambda c:c==2,limit,sign))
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

def orbit(w):
    return {tuple(w[sum((s>>j&1)<<p[j] for j in range(4))] for s in range(16))
            for p in [tuple((i+j*k)%4 for j in range(4)) for i,k in product(range(4),(-1,1))]}

def audit(p,k,edges,tab,old,robust=True):
    den=tab[0]
    assert type(den)==int and den>0
    table=tab[1:]
    m=len(p)
    assert m==1<<old
    mass=[0]*m
    for s,t,v in table:
        assert all(type(a)==int for a in [s,t,v]) and 0<=s<m and 0<=t<2**k and v>0
        mass[s]+=v
        selected=s+(t<<old)
        assert all(any(selected>>i&1 for i in e) for e in edges)
    assert sum(mass)==9*den
    assert all(x*sum(p)==9*den*u for x,u in zip(mass,p))
    def counts(A):
        out=[0]*m
        for s,t,v in table:
            if t&A==A:out[s]+=v
        return out
    def lower(v,r,b,num=2):
        if not robust:return
        # Check the linear bounds for every subset of active states,
        # at the common threshold num/4, rather than choosing it per table.
        vals=[4*r0-num*h for r0,h in zip(v,mass) if h]
        sums=[den*r*num-4*b]
        for val in vals:
            sums.extend([v0+val for v0 in sums])
        assert min(sums)>=0
    single=[counts(1<<i) for i in range(k)]
    for v in single:
        assert sum(v)==4*den
        lower(v,4,den)
        inv=[a-b for a,b in zip(mass,v)]
        lower(inv,3,den);lower(inv,4,den)
    two={}
    for i,j in choose(range(k),2):
        hit=counts(2**i+2**j);joint=sum(hit);two[i,j]=joint
        assert den<=joint<=3*den
        parity=[x+y-2*z for x,y,z in zip(single[i],single[j],hit)]
        nobody=[w-x-y+z for w,x,y,z in zip(mass,single[i],single[j],hit)]
        lower(parity,4,2*den-joint)
        lower(nobody,4,joint-2*den,1)
        lower([w-x for w,x in zip(mass,hit)],4,2*den,3)
    for i,j,l in choose(range(k),3):
        T=sum(counts(2**i+2**j+2**l))
        P=two[i,j]+two[i,l]+two[j,l]
        assert T<=2*den and P-T-3*den<=3*den and P-2*T>=2*den

def main():
    polys={i:generators(i) for i in (2,3,4)}
    print("reverse-order vertices",list(map(len,polys.values())),flush=True)
    missing={'C4':polys[4].copy(),'C3':polys[3].copy(),'C2':polys[2].copy(),'Y':polys[3].copy()}
    for name,p,tab in load("fringe22"):
        k=3 if name=='Y' else 4
        if name=='C4':
            assert tuple(p) in missing[name]
            missing[name]-=orbit(p)
        else:
            idx={'C2':[0,1,0,1],'C3':[0,1,0,2],'Y':[0,1,2]}[name]
            b=[0]*(2**len(set(idx)))
            for i in range(len(b)):
                b[i]=p[sum(((i>>x)&1)<<j for j,x in enumerate(idx))]
            assert sum(b)==sum(p)
            missing[name].remove(tuple(b))
        E=[(i,4+i,4+(i+1)%4) for i in range(4)] if k==4 else [(0,3,4),(1,3,5),(2,3,6),(4,5,6)]
        audit(p,4,E,tab,k)
    assert not any(missing.values())
    for i,V,T in load('tiles22'):
        if i>=2:V=V[9:]+V[:9]
        E=[e for e in choose(range(11),3) if any(3*V[j]==sum(V[h] for h in e) for j in e)]
        assert len(E)==9
        for p,tab in zip([[2,3,3,1],[4,1,1,3]],T):audit(p,9,E,tab,2)
    for n in [8,9,10]:
        for E,tab in load('cr'+str(n)):audit([9],n,E,tab,0,False)
    print('DUAL INTEGER AUDIT PASSED')
if __name__=='__main__':main()
