"""Recheck all positive exclusions in check757_v8.py.
Uses block bitmasks and independently computes transversal numbers via a
set-cover dynamic program on subsets of edges. The search is shared.
"""
import check757_v8 as v
from functools import cache
from collections import Counter
total=Counter()

def bits(s):
    while s:
        b=s&-s
        yield b
        s-=b

def parts(s):
    if not s:
        yield ()
        return
    b=s&-s
    rem=s-b
    t=rem
    while True:
        for tail in parts(rem-t):yield (t+b,)+tail
        if not t:break
        t=(t-1)&rem

def verify(E,good):
    hit={x:sum(1<<i for i,e in enumerate(E) if x in e)
         for x in set().union(*E)}
    boundary=[x for x,a in hit.items() if a.bit_count()<3]
    idx=list(map(hit.get,boundary))
    full=(1<<len(E))-1
    @cache
    def opt(uncovered):
        if not uncovered:return 0
        e=E[uncovered.bit_length()-1]
        return 1+min(opt(uncovered&~hit[x]) for x in e)
    @cache
    def price(mask):
        u=full
        for bit in bits(mask):u&=~idx[bit.bit_length()-1]
        return 293*opt(u)
    always=set(good)
    for x in hit:
        if hit[x].bit_count()==3:
            always.update(y for y in boundary if hit[y].bit_count()==1 and hit[x]&hit[y])
    fixed=sum(1<<j for j,x in enumerate(boundary) if x in always)
    ext=(1<<len(boundary))-1
    base=69*(len(hit)-len(boundary))+67*len(E)+19
    if base-19*len(boundary)>=price(0):return True
    for part in parts(ext):
        singles=sum(g for g in part if g.bit_count()==1)
        if singles&fixed:continue
        real=[g for g in part if g.bit_count()>1]
        start=base-19*len(real)+69*singles.bit_count()
        if start>=price(0):continue
        for flag in range(1<<len(real)):
            high=[g for j,g in enumerate(real) if flag>>j&1]
            low=[g for g in real if g not in high]
            total["cases"]+=1
            c=start+117*len(high)
            # Iterate until the forced unavailability lower bound stabilizes.
            while c<price(0):
                if any(price(x)<=c for x in bits(sum(low))):break
                if any(price(x+y)<=c for j,g in enumerate(low) for h in low[:j]
                       for x in bits(g) for y in bits(h)):break
                new=start
                for g in high:
                    n=sum(price(x)<=c for x in bits(g))
                    new+=(117,117,157,178)[min(n,3)]
                if new<=c:return False
                c=new
    return True

original=v.excluded
def compare(E,good):
    value=original(E,good)
    if value:
        assert verify(E,good),(E,good)
        total["confirmed"]+=1
    return value
v.excluded=compare
v.main()
print(total)
assert total["confirmed"]==1625
