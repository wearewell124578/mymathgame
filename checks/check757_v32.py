"""Exact per-star bounds for Erdos 757, draft 32. Python 3.10+, standard library."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as sets, combinations, product
from collections import Counter, defaultdict

if not __debug__:
    raise SystemExit("Run without -O.")

# S one residual edge, I isolated point, P two edges, K subdivided K4,
# O all remaining components.
kinds = 'SIPKO'
p = F(6,25)
y = F(27,100)
q = F(50,243)
a,c = (1-q)**2,q*q
G = a*(2-a*a-(1-c)**2)
alpha = (1-q)*(1-a*a)
z = F(125,729)
fee = dict(zip(kinds, (F(1,27), (F(1,6)-(1-q)**3/3)/3,
             (F(5,18)-F(2,3)*y*(1-4*q))/9,F(5,162),F(1,36))))
rate = dict(zip(kinds, (p,F(1),y,F(0),F(0))))
leave = dict(zip(kinds,(alpha,a,F(1),F(0),F(0))))
eps = F(1,58320)

def stay(arm):
    u,v = (rate[j] for j in arm)
    return (2*(1-u)+2*(1-v)+1-u*v)/5

def calc(arms):
    total = z
    for j,(u,v) in enumerate(arms):
        other = [arm for i,arm in enumerate(arms) if i!=j]
        total -= F(25,729)*rate[u]*rate[v]*min(leave[u],leave[v])
        k = arms[j].count('S')
        total += (G*p/6)*k*(1-(p/2 if k==2 else 0))*stay(other[0])*stay(other[1])
        for w,t in ((u,v),(v,u)):
            if w=='K':
                M = max(rate[x] for ar in other for x in ar)
                total += F(1,24)*F(5,8)*F(25,81)*(1-rate[t])*(1-M)**2
    return total

def table():
    pairs = list(sets(kinds,2))
    gaps = []
    mix = defaultdict(list)
    for arms in sets(pairs,3):
        types = sum(arms,())
        value = calc(arms)
        gap = value - sum(fee[v] for v in types)
        assert gap>=eps, (arms,gap)
        gaps.append((gap,arms))
        if set(types)<=set('SO'):
            mix[types.count('S')].append(value)
    assert len(gaps)==680 and min(gaps)[0]==eps
    s3,s4 = min(mix[3]),min(mix[4])
    assert s3>F(2117,10000) and s4>F(218,1000)
    assert 4*s3+3*s4>F(3,2)
    assert F(15)-7*z-F(124,9)==F(16,729)
    assert all(F(5,54)-v>=F(1,18) for v in fee.values())
    print('680 star types, min slack',min(gaps))
    print('mixed example',s3,s4,4*s3+3*s4)

def terminals():
    E = ('015','236','024','134','567')
    A,B,C,D = set('0123'),set('4'),set('56'),set('7')
    mass = {(2,0,1,0):F(1,4),(1,1,1,0):F(1,4),
            (0,1,2,0):F(1,8),(2,0,0,1):F(3,8)}
    covers = defaultdict(list)
    for U in combinations('01234567',3):
        if all(set(U)&set(e) for e in E):
            covers[tuple(len(z&set(U)) for z in (A,B,C,D))].append(U)
    assert [len(covers[key]) for key in mass]==[6,4,1,2]
    for i in '01234567':
        assert sum(mass[key]/len(group) for key,group in covers.items()
                   for U in group if i in U)==F(3,8)
    print('K terminal: all eight marginals 3/8')
    # Direct verification that the three local arithmetic blocks have no
    # additional formal two-term sum collisions. Repeated addends allowed.
    blocks = [
        ([(2,0),(0,2),(1,1)],{(0,1,2)}),
        ([(7,0,0),(0,7,0),(0,0,7),(4,1,2),(2,4,1),(1,2,4)],
          {(0,5,3),(1,3,4),(2,4,5)}),
        ([(4,0,0,0),(0,4,0,0),(0,0,4,0),(0,0,0,4),(2,2,0,0),
           (1,1,2,0),(1,1,0,2)],{(0,1,4),(2,4,5),(3,4,6)})]
    for V,expected in blocks:
        assert len(set(V))==len(V)
        seen=set()
        for i,j in combinations(range(len(V)),2):
            vec=tuple(x+y for x,y in zip(V[i],V[j]))
            assert vec not in seen
            seen.add(vec)
        found={(i,j,k) for i,j in combinations(range(len(V)),2) for k in range(len(V))
               if all(x+y==2*w for x,y,w in zip(V[i],V[j],V[k]))}
        assert expected==found
        assert all(len(set(x)&set(y))<=1 for x,y in combinations(found,2))
    print('three arithmetic cells verified')

def marked():
    # 'i' is a requested isolate; 'p' is a requested leaf of P.
    # The initial flags and proposal probabilities are unchanged.
    rate.update(i=F(2,3),p=y)
    leave.update(i=a,p=F(1))
    ti=F(1,6)+(1-q)**3/3
    tp=F(181,600)
    top={x:F(0) for x in kinds}
    top.update(i=ti,p=tp)
    bill_i=F(4,9)-(1-(1-q)**3)/3
    bill_p=F(2,3)*tp
    fee['i']=fee['I']+(bill_i-F(1,6))/3
    fee['p']=fee['P']+(bill_p-F(1,6))/2
    assert fee['i']==F(1,27) and fee['p']==F(433,9720)
    assert (1-rate['i']*(1-q)**3)/3+F(2,3)*ti==F(4,9)
    assert (1-y)/3+bill_p==F(4,9)
    assert y*q/3>=fee['p']-fee['P']
    assert 6*max(fee.values())+eps<F(5,9)
    data={}
    for u,v in sets(kinds+'ip',2):
        h=rate[u]*rate[v]*min(leave[u],leave[v])
        miss=(2*rate[u]*leave[u]*(1-top[v])+2*rate[v]*leave[v]*(1-top[u])+h)/5
        new=1-(1-top[u])*(1-top[v])
        k=(u,v).count('S')
        s=G*p/6*k*(1-(p/2 if k==2 else 0))
        bonus=sum(F(1,24)*F(5,8)*F(25,81)*(1-rate[t]) for w,t in ((u,v),(v,u)) if w=='K')
        data[u,v]=(new,miss,h,s,bonus,max(rate[u],rate[v]),stay((u,v)),fee[u]+fee[v])
    out=[]
    for arms in sets(list(data),3):
        H=[data[e] for e in arms]
        val=z-sum(F(25,729)*row[2]+row[-1] for row in H)
        for j,(new,miss,h,s,bonus,m,w,tax) in enumerate(H):
            x1,x2=H[j-1],H[j-2]
            val+=(1-new)*(s*x1[6]*x2[6]+bonus*(1-max(x1[5],x2[5]))**2)
            val+=F(100,729)*new*max(x1[6]*x2[6],1-x1[1]-x2[1])
            val+=F(80,729)*x1[0]*x2[0]*(1-miss)
        val+=F(64,729)*H[0][0]*H[1][0]*H[2][0]
        assert val>=eps,(arms,val)
        out.append((val,arms))
    assert len(out)==4060 and min(out)[0]==eps
    print('Requested marginals:',len(out),'types, min slack',min(out))

def anchors():
    # Extra edge {0,25,50} has middle 0. Check indices through 511.
    z=[0,4807498321,7778695679]
    A=sum(z)
    while len(z)<512:
        z.append(2*z[-2]-z[-3])
    assert len(set(z))==512 and A not in z
    assert z[25]==-z[50]==12586269025
    assert 20*A*A<10**22 and 8**128>16*(1+10**22)*5**128
    index={x:i for i,x in enumerate(z)}
    found=set()
    sums=set()
    for i,j in combinations(range(512),2):
        x=z[i]+z[j]
        assert x not in sums
        sums.add(x)
        if x%2==0 and x//2 in index:
            found.add((i,j,index[x//2]))
    assert found=={(i,i+3,i+1) for i in range(509)}|{(25,50,0)}
    for i in range(1,9):
        for j in range(1,10-i):
            bound=min(i+j*(j-1)//2,j+i*(i-1)//2)
            assert bound<=2*(i+j)-3
    print('Anchor prefix:',len(sums),'distinct pair sums,',len(found),'APs')

def constants():
    # Check the update probabilities without binomial closed forms.
    gain=F(0)
    hazard=F(0)
    for u in product(range(2),repeat=6):
        weight=q**sum(u)*(1-q)**(6-sum(u))
        if u[0]+u[1]==0:
            gain += weight*max(u[2]+u[3],u[4]+u[5])
        if u[1]==0 and sum(u[2:]):
            hazard += weight
    assert gain==G and hazard==alpha
    assert 408240*eps==7
    assert (408240//6-3,408240*2//9+7,408240*5//9+1-3*68037)==(68037,90727,22690)
    print('S: G =',G,'alpha =',alpha)

if __name__=='__main__':
    anchors()
    constants()
    terminals()
    table()
    marked()
    print('V32 CHECKS PASSED')
