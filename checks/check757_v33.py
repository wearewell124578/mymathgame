"""Exact non-designated and designated calculation with five-colour P decisions."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as comb,product

q=F(50,243)
a,c=(1-q)**2,q*q
p,y,eta=F(8,25),F(2,7),F(14,125)
r=(5*y-1)/10
G=a*(2-a*a-(1-c)**2)
alpha=(1-q)*(1-a*a)
z=F(125,729)
kinds='SIPKOi'
gamma=G/6/F(100,729)
feeO=F(1,36)
feeP=(F(5,18)-F(2,3)*y*(1-4*q)-feeO)/8
fee=dict(zip(kinds,[F(1,27),(F(1,6)-(1-q)**3/3)/3,feeP,F(5,162),feeO,F(1,27)]))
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
        if 'P' in x and 'P' in t:return max(0,a+b-1)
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
    assert len(out)==8436 and min(by_kind)[0]==eps
    assert sum(set('sj').isdisjoint(''.join(ar)) for _,ar in out)==1771
    assert sum(set('sji').isdisjoint(''.join(ar)) for _,ar in out)==680
    print('Typed star bounds:',len(out),'minimum adjusted surplus',min(by_kind))
    assert 6*max(fee.values())+eps<F(5,9)
    assert F(5,18)-9*feeO<=F(1,6)-F(1,9)
    assert F(4,9)-F(1,6)==F(4,9)+3*(fee['i']-F(5,54))
    assert max(fee.values())==F(1,27) and r==F(3,70)
    assert F(7,1458)*58320==280
    assert eps+F(2,9)==F(331,1458)

def extra_checks():
    # Subdivided K4 cover table in Appendix A.
    edges=['015','236','024','134','567']
    dist=[(F(1,4),'125 035 235 016 126 036'),(F(1,4),'245 345 046 146'),
          (F(1,8),'456'),(F(3,8),'127 037')]
    marginal=[F(0) for _ in range(8)]
    for mass,words in dist:
        for C in words.split():
            assert len(C)==3 and all(set(C)&set(edge) for edge in edges)
            for u in C:
                marginal[int(u)]+=mass/len(words.split())
    assert marginal==[F(3,8)]*8
    def posterior(k):
        def g(b):
            t=F(1,3)+(-F(1,2))**k*(b-F(1,3))
            return t*(2-t)
        return g(0)**2*g(1)
    assert posterior(2)==F(147,1024)
    assert posterior(4)==F(135,256)**2*F(39,64)>F(1,6)
    assert 1458//6-3==240 and 1458*5//9+1-3*240==91
    print('K distribution, conditional bounds, numerical constants passed')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    cond()
    compute()
    extra_checks()
