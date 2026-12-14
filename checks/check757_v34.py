"""Erdos 757 v34. Exact checks. No third party imports."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as comb,product

q=F(50,243)
a,c=(1-q)**2,q*q
p,y,eta=F(5,17),F(2,7),F(14,125)
r=(5*y-1)/10
G=a*(2-a*a-(1-c)**2)
alpha=(1-q)*(1-a*a)
z=F(125,729)
kinds='SIPKOi'
gamma=G/6/F(100,729)
feeO=F(1,36)
feeP=(F(5,18)-F(2,3)*y*(1-4*q)-feeO)/8
fee=dict(zip(kinds,[F(1,27),(F(1,6)-(1-q)**3/3)/3,feeP,(F(5,162)+F(1,864)),feeO,F(1,27)]))
rate=dict(zip(kinds,[p,F(1),y,F(0),F(0),F(0)]))
leave=dict(zip(kinds,[alpha,a,F(1),F(0),F(0),F(0)]))
top=dict(zip(kinds,[F(0),F(0),F(0),F(1,16),F(0),F(1,6)]))

def cond():
    b=[F(4,9),F(2,3)]
    o=[F(25,81),F(11,27),F(5,9)]
    delta=[q-max(b[i]*o[j]*o[k] for i,j,k in product(range(2),range(3),range(3)) if i+j+k==m) for m in range(5)]
    d=[1-q,F(17,27),F(1,3)]
    vals=[(delta[m]*d[i]*d[j]*d[k], (m,i,j,k)) for k,j,i,m in comb(range(5),4) if m+i+j+k<=5]
    assert min(vals)[0]>F(19,1000)
    assert (1-a-(1-a)**2-2*a*c)/4+F(3,4)*F(19,1000)>gamma*eta
    assert 2*q*(1-q)**3*(1+q)/4>gamma*eta
    assert 1-a>eta
    print('delta',delta,'min',min(vals))

rate.update(s=p*(1-q),j=1-q)
leave.update(s=F(1),j=F(1))
fee.update(s=fee['S'],j=fee['I'])
top.update(s=F(0),j=F(0))

def compute():
    data={}
    for u,v in comb(kinds+'sj',2):
        h=r if u==v=='P' else rate[u]*rate[v]
        off=h*min(leave[u],leave[v])+2*sum(rate[w] for w in (u,v) if w in 'sj')
        B=1-(1-top[u])*(1-top[v])
        k=(u,v).count('S')
        s=G*p/6*k*(1-(p/2 if k==2 else 0))
        stay=(2*(1-rate[u])+2*(1-rate[v])+1-h)/5
        data[u+v]=(off,B,s,stay,fee[u]+fee[v])
    def H(x,t):
        a,b=data[x][3],data[t][3]
        if 'II' in (x,t):return eta*(a+b)
        if 'P' in x and 'P' in t:return max(0,a+b-1+F(4,25)*r*x.count('P')*t.count('P'))
        return a*b
    out=[]
    for arms in comb(list(data),3):
        val=z
        prod=F(1)
        for j,e in enumerate(arms):
            u,v=arms[j-1],arms[j-2]
            off,B,s,w,bill=data[e]
            val-=F(25,729)*off+bill
            val+=((1-B)*s+F(100,729)*B)*H(u,v)
            val+=F(80,729)*data[u][1]*data[v][1]*w
            prod*=B
        val+=F(64,729)*prod
        out.append((val,arms))
    eps=F(7,1458)
    by_kind=[(val+''.join(ar).count('s')*F(1,35)+''.join(ar).count('j')*F(1,19),ar) for val,ar in out]
    allu=[]
    for surplus,ar in by_kind:
        vs=''.join(ar)
        for i,arm in enumerate(ar):
            if 'O' not in arm:continue
            t=max(0,sum(fee[w] for w in vs)+eps-vs.count('s')*F(1,35)-vs.count('j')*F(1,19))
            if not t:continue
            u,v=ar[i-1],ar[i-2]
            def C(b):
                _,B,s,_,_=data[b]
                return B+(1-B)*gamma*p*b.count("S")
            U=F(25,81)+F(20,81)*(C(u)+C(v))+F(16,81)*data[u][1]*data[v][1]
            allu.append((U*t/(t+surplus-eps),ar,arm))
    assert (len(out),len(allu))==(8436,5185)
    print('G:',len(out),min(by_kind),'| O cap:',len(allu),max(allu))
    assert max(allu)[0] < F(4,9)
    assert min(by_kind)[0]==eps

from itertools import permutations, combinations
from functools import cache
from math import prod,lcm
s=(1-p*(1-q))/3
kfee=F(10,324)+F(1,864)
fees=dict(S=F(1,27),O=F(1,36),K=kfee,C=kfee,J=0,X=F(1,108))
L=lcm(240,6,s.denominator,21)
M=range(8)
# K cover masses
rows=[(3,'125 035 126 036'),(4,'235 016'),(5,'245 345 046 146'),(10,'456'),(15,'127 037')]
def Kopts(a,rows,t):
    w=sum(a)
    labels=[1<<i for i in range(3) for _ in range(a[i])]
    edge=list(map(set,['015','236','024','134','567']))
    for word in permutations('01234567',w):
        if any(labels[i]==labels[i+1] and any({word[i],word[i+1]}<=e for e in edge) for i in range(w-1)):
            continue
        if ('4' in word)!=(t=='C'):continue
        masses=[0]*8
        for n,opts in rows:
            for o in opts.split():
                hit=0
                for v,b in zip(word,labels):
                    if v in o:hit|=b
                masses[hit]+=n
        yield tuple(masses)
def Oopts(a):
    bits=[1<<i for i,n in enumerate(a) if n]
    assert len(bits) in [1,2,3]
    def emit(ms):
        return tuple(ms.get(i,0) for i in M)
    yield emit({0:4,sum(bits):2})
    if len(bits)>1:yield emit({0:6-2*len(bits),**{b:2 for b in bits}})
    if len(bits)>2:
        for b in bits:
            yield emit({0:2,b:2,7-b:2})
        yield emit({0:3,3:1,5:1,6:1})
def dist(t,a):
    if t in 'KC':
        yield from Kopts(a,rows,t)
    if t=='O':yield from Oopts(a)
    if t=='S':
        yield tuple((1-s*sum(a)) if i==0 else s*a[i.bit_length()-1] if i in [1,2,4] else F(0) for i in M)
    if t in 'JX':
        probability=F(1,6) if t=='X' else q/3
        yield tuple((1-probability) if i==0 else probability*a[i.bit_length()-1] if i in [1,2,4] else F(0) for i in M)
UP=[us for us in range(1,256) if all(not (us>>i&1) or us>>j&1 for i in M for j in M if i&j==i)]
def trim(d):
    # For a fixed type, all rows have the same mass. Keep rows minimal
    # for stochastic dominance on subsets of the three arms.
    if len(d)<2:return d
    def fv(row):return [sum(row[i] for i in M if us>>i&1) for us in UP]
    kept=[]
    for x in sorted(d,key=lambda a:sum(m*bin(i).count('1') for i,m in enumerate(a))):
        f=fv(x)
        if any(all(u<=v for u,v in zip(k,f)) for _,k in kept):continue
        kept.append((x,f))
    return [x for x,_ in kept]
@cache
def options(t,a):
    d=trim(set(dist(t,a)))
    def entry(row,u):
        x=sum(y for i,y in enumerate(row) if i&u==0)*L
        assert x%sum(row)==0
        return int(x//sum(row))
    assert d
    return sorted(set(tuple(entry(row,u) for u in range(1,8)) for row in d))
shapes=list(product(range(3),repeat=3))[1:]
blocks=sorted((a,t) for t in fees for a in shapes if (t!='S' or max(a)<=1) and (t not in 'XJ' or sum(a)<=1))
def profiles(left=(2,2,2),start=0,h=()):
    if not any(left):
        if len(h)==2 and all(t=='S' for a,t in h):return
        if len(h)==1 and h[0][1] in 'KC':return
        if sum(t in 'JX' for a,t in h)>1:return
        if any(tuple(sorted((tuple(a[i] for i in perm),t) for a,t in h))<h for perm in permutations(range(3))):return
        yield h
        return
    for idx in range(start,len(blocks)):
        a,t=blocks[idx]
        diff=tuple(x-y for x,y in zip(left,a))
        if min(diff)>=0:yield from profiles(diff,idx,h+((a,t),))
def worst(h,omit_x=False):
    # For each block use the seven avoidance probabilities. Combine by IE.
    D=L**len(h)
    lo=D
    for d in product(*([(L,)*7] if omit_x and t=="X" else options(t,a) for a,t in h)):
        x1,x2,x3,x4,x5,x6,x7=map(prod,zip(*d))
        lo=min(lo,D-x1-x2-x4+x3+x5+x6-x7)
        if not lo:break
    return F(lo,D)
def code(h):
    return '.'.join(sorted(t+''.join(str(i)*c for i,c in enumerate(a)) for a,t in h))

def check_forbidden():
    E=((0,1,2),(0,3,4),(0,5,6),(1,3,5),(2,4,6))
    def vanishes(orientation):
        a=[[F(2 if i==j else -int(i in e)) for i in range(7)] for j,e in zip(orientation,E)]
        piv=[]
        for c in range(7):
            k=len(piv)
            j=next((r for r in range(k,len(a)) if a[r][c]),None)
            if j is not None:
                a[k],a[j]=a[j],a[k]
                a[k]=[v/a[k][c] for v in a[k]]
                for r in range(len(a)):
                    if r!=k:
                        a[r]=[v-a[r][c]*w for v,w in zip(a[r],a[k])]
                piv.append(c)
        free=[i for i in range(7) if i not in piv]
        sol=[tuple(-a[piv.index(i)][j] if i in piv else int(i==j) for j in free) for i in range(7)]
        if len(set(sol))<7:return 'equal'
        pairs=[tuple(x+y for x,y in zip(u,v)) for u,v in combinations(sol,2)]
        if len(set(pairs))<21:return 'sums'
        return 'possible'
    from collections import Counter
    cnt=Counter(map(vanishes,product(*E)))
    assert cnt=={'equal':204,'sums':39}
    print('F7:',dict(cnt))

def S_bounds():
    # Conditional on all remote choices. Each other pinned block
    # occurs in only one of these six independent trials.
    def win(probs):
        out=F(0)
        for bits in product(range(2),repeat=6):
            mass=prod(a if b else 1-a for a,b in zip(probs,bits))
            sc=[sum(bits[i:i+2]) for i in (0,2,4)]
            mx=max(sc)
            if not mx:out+=mass
            elif sc[0]==mx:out+=mass*(1+F(sc.count(0),sc.count(mx)))
            elif sc[0]:out+=mass
        return out
    vals=[win([q]*6)]
    for i in range(1,6):
        rates=[q]*6
        rates[i]=0 if i==1 else F(10,27)
        vals.append(win(rates))
    v1=min(vals)
    for i,j in comb(range(1,6),2):
        rates=[q]*6
        rates[i]=0 if i==1 else F(10,27)
        rates[j]=0 if j==1 else F(2,3) if j==i else F(10,27)
        vals.append(win(rates))
    assert v1>=F(18,25) and min(vals)>=F(63,100)
    print('S: single, double pin minima',v1,min(vals))

def K_bounds():
    labels='01234567'
    edges='015 236 024 134 567'.split()
    end=[(2,'125 035 235 016 126 036'),(3,'245 345 046 146'),(8,'456 127 037')]
    for tbl,tot,nums in [(rows,80,[30]*8),(end,48,[17]*4+[20]*3+[16])]:
        def mass(prop):return sum(w for w,cc in tbl for c in cc.split() if prop(set(c)))
        assert mass(lambda c:len(c)==3 and all(c.intersection(e) for e in edges))==tot
        assert [mass(lambda c:v in c) for v in labels]==nums
        triple=min(mass(lambda c:len(c.intersection(t))>=2) for t in combinations(labels,3))
        pairs=min(mass(lambda c:c.intersection(t[:2]) and c.intersection(t[2:]))
            for t in permutations(labels,4) if not any(set(t[:2])<=set(e) for e in edges))
        assert triple*8>=tot and pairs>=(8 if tot==80 else 4)
        if tot==48:
            assert [mass(lambda c:v in c and '7' not in c) for v in labels[:-1]]==[9]*4+[20]*3
        print('K table',tot,'triple',triple,'two pairs',pairs)
    assert 9*kfee-F(9,864)==9*F(5,162)
    assert max(fees.values())<=F(1,27)
    assert fee['P']-y*q/3==F(5,672)<F(1,108) and fee['I']<0
    assert F(9,32)*F(1,3)>=F(1,12) and F(2,3)*F(20,32)*F(1,4)>=F(1,12)
    for gcount in range(5):
        assert max(0,F(3,4)*(1-gcount*F(4,9))/3)>=F(3-gcount,36)
    a=[183,258,249,300,216,108,198,288,0,-229,-326,-299,-388,-264,-132,-210,-288]
    assert len(set(a))==17
    assert all(len({abs(x-y) for x,y in combinations(four,2)})>=5 for four in combinations(a,4))
    H={tuple(j+int(i) for i in e) for j in [0,9] for e in edges}|{(4,5,8),(8,13,14),(7,8,16)}
    actual=set()
    for t in combinations(range(17),3):
        x0,x1,x2=sorted(a[i] for i in t)
        if x0+x2==2*x1:actual.add(t)
    assert actual==H
    assert min(n for n in range(8) if any(all(set(c).intersection(e) for e in H)
                  for c in combinations(range(17),n)))==7
    assert all(not('7' in c and ('4' in c or '5' in c)) for c in combinations(labels,3)
                    if all(set(c).intersection(e) for e in edges))
    print('17-point example verified')

def audit_profiles():
    budget=F(14,81)
    assert 4*fees['S']+2*fees['X']<=budget
    R=3*s
    w=(1-p+p*F(18,25))/3
    two=(R**3+3*p*R*R*(F(63,100)-q))*2/27
    jcase=2*R*R*(q+(1-q)*F(10,81))/27
    special={'S01.S02.S12':two,'S01.S012.S2':two,'J2.S01.S012':jcase,
             'K0012.S12':w/10,'K012.S012':w/8}
    olist={'O012.S012','O0012.S12','O0011.S2.S2','K2.O0011.S2',
           'O00112.S2','O0011.O2.S2','K22.O0011','K2.K2.O0011','K12.O0012'}
    # If the repeated O has price <=1/54, it pays for itself here.
    # Otherwise this block has the high-price structure of section 5.
    seen=set()
    results=[]
    blind=[]
    for h in profiles():
        name=code(h)
        cost=sum(fees[t]*sum(a)-F(9,864)*(t=='C') for a,t in h)
        if any(t=='X' for a,t in h) and any(t=='O' and sum(a)==1 for a,t in h):
            blind.append((cost-worst(h,True),name))
        val=cost-worst(h)
        if val>budget:
            seen.add(name)
            if name in special:
                val=cost-special[name]
            else:
                assert name in olist
                m=max(sum(a) for a,t in h if t=='O')
                assert cost-m*F(1,108)<=budget
                val=max(cost-m*F(1,108),cost-w/12)
        assert val<=budget,(name,val)
        results.append((val,name))
    assert seen==set(special)|olist and len(results)==3754
    assert len(blind)==498 and max(blind)[0]<=budget
    print('B:',len(results),'special:',len(seen),'max:',max(results))
    print('P common with ignored leaf:',len(blind),max(blind))
    print('Tight labels:',sorted(seen))
    assert 36*F(7,1458)==budget and 12*F(7,1458)>F(1,18)>11*F(7,1458)
    assert F(7,1458)+budget==F(259,1458)

def ten_vertex_check():
    from collections import Counter
    star=[(0,1,2),(0,3,6),(1,4,7),(2,5,8),(9,3,7),(9,4,8),(9,5,6)]
    def analyze(o):
    
        mat=[[F(2 if j==a else -int(j in e)) for j in range(10)] for e,a in zip(star,o)]
        I=[]
        for c in range(10):
            k=len(I)
            y=next((j for j in range(k,len(mat)) if mat[j][c]),None)
            if y is None:continue
            I.append(c)
            mat[k],mat[y]=mat[y],mat[k]
            mat[k]=[a/mat[k][c] for a in mat[k]]
            for j in range(len(mat)):
                if j!=k and mat[j][c]:mat[j]=[x-mat[j][c]*a for x,a in zip(mat[j],mat[k])]
        J=[j for j in range(10) if j not in I]
        r=[tuple(F(j==i) if i in J else -mat[I.index(i)][j] for j in J) for i in range(10)]
        if len(set(r))<10:return "equal"
        pairs=[tuple(a+b for a,b in zip(x,y)) for x,y in combinations(r,2)]
        if len(set(pairs))<45:return "sum"
        return 'possible'
    ct=Counter(analyze(o) for o in product(*star) if len(set(o))==7)
    assert ct=={'sum':252,'equal':30}
    print('Locked triangle:',dict(ct))
    A=[78,378,228,69,243,0,60,108,114,156]
    assert all(len({abs(x-y) for x,y in combinations(g,2)})>=5 for g in combinations(A,4))
    patterns=set(star[:4]+[(3,4,9),(6,7,9),(0,5,9)])
    assert {e for e in combinations(range(10),3)
            if 3*sorted(A[i] for i in e)[1]==sum(A[i] for i in e)}==patterns
    # All possible arm representatives at the three subdividing vertices.
    ds=[(3,4),(6,7),(0,5)]
    choices=[t for t in product(*ds) if len({x%3 for x in t})==3]
    assert len(choices)==2 and all(not set(t)&{0,1,2} for t in choices)
    assert 3*(1+4+8+16+32+64)*4==1500 and 3*(1+4+8+16)*4==348
    assert 2*1500+125==3125 and 2*348+9==705
    print('10-point double-edge example verified')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions')
    check_forbidden()
    ten_vertex_check()
    cond()
    compute()
    S_bounds()
    K_bounds()
    audit_profiles()
    print('PASS')
