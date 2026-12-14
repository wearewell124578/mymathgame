"""Independent audit of the finite probability certificate. No import of check757_v32."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement as multiset

if not __debug__:
    raise RuntimeError('Use standard Python, not -O')

def coin(bits, den=3):
    return F((den-1)**bits.count(0),den**len(bits))

# A focus incidence of S lies at the first of three labels.
# Compute the switch probability directly given target=0 and a pivotal trial.
def proposal(old_on, pivotal):
    mass=F(0)
    for current in ([0] if old_on else [1,2]):
        for bits in product(range(2),repeat=5):
            trials = (pivotal,)+bits
            count = [sum(trials[i:i+2]) for i in (0,2,4)]
            if count[current] or not max(count):
                continue
            winners = [i for i,j in enumerate(count) if j==max(count)]
            if old_on or 0 in winners:
                weight = F(50**sum(bits)*193**bits.count(0),243**5)
                mass += weight if old_on else weight/len(winners)
    return mass/(1 if old_on else 2)

trigger=proposal(False,1)
drop=proposal(True,0)
r={'S':F(24,100),'I':F(1),'P':F(27,100),'K':F(0),'O':F(0)}
risk={'S':drop,'I':F(193,243)**2,'P':F(1),'K':F(0),'O':F(0)}

# Costs calculated directly from the number of vertices and coverage expenses.
def cost(N, capacity, expected):
    return F(5,54)+(expected-F(4*N,9))/capacity
fee = {'S':cost(3,6,1),'I':cost(1,3,F(1,3)*(1-risk['I'])),
       'P':cost(5,9,F(1,3)+F(2,3)*(2-r['P']*(1-4*F(50,243)))),
       'K':cost(8,9,3),'O':cost(7,12,F(7,3))}
assert min(F(5,54)-x for x in fee.values())>=F(1,18)

r.update(i=F(2,3),p=r['P'])
risk.update(i=risk['I'],p=risk['P'])
boost={k:F(0) for k in r}
boost['i']=(F(4,9)-F(1,3)*(1-r['i']*F(193,243)**3))/F(2,3)
boost['p']=(F(4,9)-F(1,3)*(1-r['p']))/F(2,3)
fee['i']=cost(1,3,F(4,9)-F(1,6))
fee['p']=fee['P']+(boost['p']*F(2,3)-F(1,6))/2
assert r['p']*F(50,243)/3 >= fee['p']-fee['P']
assert 6*max(fee.values())+F(1,58320)<F(5,9)

def outcomes(types):
    # Opposite endpoints on an arm have consecutive indices i and i^1.
    pairs=((0,1),(2,3),(4,5))
    value=F(0)
    for x in product(range(2),repeat=6):
        empty=[pair for pair in pairs if not any(x[i] for i in pair)]
        if not empty:
            loss=sum(r[types[i]]*r[types[j]]*min(risk[types[i]],risk[types[j]])
                     for i,j in pairs if x[i] and x[j])
            value+=coin(x)*(1-loss)
            continue
        # Condition on all six flags before taking the stronger survival bound.
        # This can be a little stronger than averaging first in the main proof.
        added=F(1)
        survival=F(1)
        losses=F(0)
        for i,j in pairs:
            if (i,j) in empty:
                added*=1-(1-boost[types[i]])*(1-boost[types[j]])
            else:
                both_off=F(1)
                worst_risk=F(1)
                no_addition=F(1)
                for u in (i,j):
                    w=types[u]
                    if x[u]:
                        both_off*=r[w]
                        worst_risk=min(worst_risk,risk[w])
                    else:
                        no_addition*=1-boost[w]
                survival*=1-both_off
                losses+=both_off*worst_risk*no_addition
        value+=coin(x)*added*max(survival,1-losses)
        if len(empty)==1:
            i,j=empty[0]
            others=[pair for pair in pairs if pair!=empty[0]]
            steps=[r[types[h]] for h in (i,j) if types[h]=='S']
            prob=trigger*(sum(steps)-(steps[0]*steps[1] if len(steps)==2 else 0))
            value+=coin(x)*(1-added)*prob*survival
            worst=max(r[types[h]] for pair in others for h in pair)
            for k in (i,j):
                if types[k]=='K':
                    value+=coin(x)*(1-added)*F(1,16)*F(15,16)*(1-r[types[k^1]])*(1-worst)**2
    return value

def check_anchor_relations():
    # Use the order-two recurrence for the centered values.
    u,v=4807498321,7778695679
    A=u+v
    # z[i]-A satisfies w[i+2]=w[i]-w[i+1].
    w=[-A,-v]
    for _ in range(510):
        w.append(w[-2]-w[-1])
    vals=[A+s for s in w]
    assert len(set(vals))==512 and 0 not in w
    doubles={x*2:i for i,x in enumerate(vals)}
    sums={}
    hit=[]
    for j in range(1,512):
        for i in range(j):
            s=vals[j]+vals[i]
            assert s not in sums
            sums[s]=(i,j)
            if s in doubles:
                hit.append((i,doubles[s],j))
    assert sorted(hit)==sorted([(i,i+1,i+3) for i in range(509)]+[(25,0,50)])
    print('Anchor recurrence cross-check passed')

def verify():
    types=list(multiset('IKOPSip',2))
    values=[]
    for arms in multiset(types,3):
        v=sum(arms,())
        prob=outcomes(v)
        gap=prob-sum(fee[z] for z in v)
        assert gap>=F(1,58320),(v,gap)
        if set(v)<=set('OS') and v.count('S') in (3,4):
            assert prob>=({3:F(2117,10000),4:F(218,1000)}[v.count('S')])
        values.append((gap,''.join(v)))
    assert len(values)==4060 and min(values)[0]==F(1,58320)
    assert sum(1 for _,w in values if w.isupper())==680
    print('Enumerated',len(values)*64,'conditional patterns. Smallest margins:')
    for gap,word in sorted(values)[:4]:
        print(word,gap)
    print('Alternate audit passed')

if __name__=='__main__':
    check_anchor_relations()
    verify()
