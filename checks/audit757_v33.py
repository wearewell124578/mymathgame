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
p=F(8,25)
r={'S':p,'P':F(2,7),'I':F(1),'O':F(0),'K':F(0),'i':F(0),'s':p*(1-q),'j':1-q}
risk={'S':drop,'P':F(1),'I':(1-q)**2,'O':F(0),'K':F(0),'i':F(0),'s':F(1),'j':F(1)}
def cost(n,cap,expenses):
    return (expenses-F(4*n,9))/cap+F(5,54)
fee={'O':cost(7,12,F(7,3)),'K':cost(8,9,3),'S':cost(3,6,1),'I':cost(1,3,(1-(1-q)**3)/3),'i':cost(1,3,F(4,9)-F(1,6))}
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
                val+=u*v*max(0,w+z-1)
            else:
                val+=u*v*w*z
    return val
@cache
def positive_single(x):
    return sum(u*w for u,_,w in positive(x))
@cache
def positive_loss(x):
    return sum(u*w for u,w,_ in positive(x))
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
if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    arms=[''.join(x) for x in comb('IKOPSisj',2)]
    vals=[(value(ar),ar) for ar in comb(arms,3)]
    assert len(vals)==8436
    assert min(vals)[0]==F(7,1458)
    print('trigger',trigger,'drop',drop,'min',min(vals))
    print('All 8436 star types passed the flag audit.')
