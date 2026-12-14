"""Exact arithmetic for mixed withdrawals. Uses Python 3.10+ and no packages."""
from fractions import Fraction as F
from itertools import product, combinations
from typing import NamedTuple

if not __debug__:
    raise SystemExit("Do not disable assertions")

I,O,L = (1,0,0),(0,1,0),(0,0,1)
ZERO = (0,0,0)
CAP = (1,1,2)
def add(*xs):
    return tuple(map(sum,zip(*xs)))

def flip(x):
    return (x[1],x[0],x[2])

def conflict(x,y):
    return sum(x)*sum(y)-sum(a*b for a,b in zip(x,y))

def fee(p):
    return F(51,8)*p*p

A,B = add(I,O,L), add(O,L)
class Role(NamedTuple):
    name:str
    used:tuple
    action:tuple
    quad:F
    linear:int
    price:int

    def soft(self,loss):
        return self.quad*loss**2+self.linear*loss

def roles():
    # "price" is in units of 1/32.
    yield Role("-", ZERO, ZERO, 1, 0, 0)
    for h,P in enumerate((0,204,106,53)):
        if h==0:
            continue
        for slots in combinations((I,O,L),h):
            for action in slots:
                yield Role("S"+str(h),add(*slots),action,1,0,P)
    for a in I,O,L:
        yield Role("D",CAP,add(a,a),1,0,128)
    def double(name,used,act,linear,price):
        return Role(name,used,act,F(1,2),linear,price)
    yield double("AC-B",B,add(I,I),0,273)
    yield double("AC-a",A,B,0,49)
    yield double("AC-b",B,B,0,114)
    yield double("BC-a",A,B,1,65)
    yield double("BC-b",B,B,1,130)
    yield double("BC-I",A,add(I,I),1,228)
    yield double("CC-a",A,B,2,81)
    yield double("CC-b",B,B,2,152)
    for c in O,L:
        yield double("AC-C",c,add(c,c),0,329)
        yield double("BB-A",A,add(I,c),0,177)
        yield double("BB-C",c,c,0,75)
        yield double("BC-0",c,ZERO,1,0)
        yield double("BC-A",A,add(c,c),1,169)
        yield double("BC-C",c,add(c,c),1,377)

def check_edges():
    table = list(roles())
    peak = {}
    n=0
    seen=set()
    for r,s in product(table, repeat=2):
        used = add(r.used,flip(s.used))
        avail = [a-b for a,b in zip(CAP,used)]
        if min(avail)<0:
            continue
        ar,bs = r.action,flip(s.action)
        for vals in product((0,F(1,2),1), repeat=sum(avail)):
            it=iter(vals)
            x,y,l = raw = tuple(sum(next(it) for _ in range(k)) for k in avail)
            hard = (conflict(ar,bs)+conflict(add(ar,bs),raw)
                    +x*y+l*(x+y))
            soft = r.soft(y+l+bs[1]+bs[2])+s.soft(x+l+ar[0]+ar[2])
            over = 32*(F(3,2)*hard+soft-sum(map(fee,vals)))-r.price-s.price
            assert over<=0, (r,s,vals,over)
            key = r.name,s.name
            peak[key] = max(peak.get(key,-10**6),over)
            seen.add(r.name)
            n+=1
    assert seen=={r.name for r in table}
    assert max(peak.values())==0
    print("Roles, ordered role pairs, local cases, maximum excess:",
          len(table),len(peak),n,max(peak.values()))
    for p in (0,F(1,2),1):
        assert 3*p<=fee(p) # BC internal edge
    costs = {r.name:r.price for r in table}
    bundles = {
        "triangle":"S2 S2 S2",
        "parallel":"S1 S2 S3",
        "D":"D D D",
        "AC":"AC-B AC-C AC-a AC-b",
        "BB":"BB-A BB-C BB-A BB-C",
        "BC-leaf":"BC-I BC-0 BC-a BC-b",
        "BC-outer":"BC-A BC-C BC-a BC-b",
        "CC":"CC-a CC-b CC-a CC-b",
    }
    saving = {}
    for key,which in bundles.items():
        w = 1 if key in ("triangle","parallel") else 2
        allowance = 24*(18*w-w*w)
        saving[key] = allowance-sum(costs[z] for z in which.split())
    assert saving == {"triangle":90,"parallel":45,"D":384,
                      "AC":3,"BB":264,"BC-leaf":345,"BC-outer":27,"CC":302}
    print("Savings in units of 1/32:",saving)
    assert 32*(F(3,4)*17-2*fee(F(1,2))*2-fee(1))==0
    assert 32*(F(3,4)*17-6*fee(F(1,2)))==102

def check_arms():
    # A support matching is safe for every injective assignment.
    # Vertices in this small auxiliary graph stand for distinct kernel edges.
    shapes = [
        ("triangle", ((0,1),(1,2),(2,0))),
        ("parallel with tail", ((0,1),(0,1),(0,2))),
        ("tree star", ((0,1),(0,2),(0,3))),
        ("tree path", ((0,1),(1,2),(2,3))),
        ("parallel and separate", ((0,1),(0,1),(2,3))),
        ("cherry and separate", ((0,1),(0,2),(3,4))),
        ("three separate", ((0,1),(2,3),(4,5))),
    ]
    for name,edges in shapes:
        ok = [z for z in product(range(2),repeat=3)
              if len({e[i] for e,i in zip(edges,z)})==3]
        far = max(sum(u!=v for u,v in zip(z,w)) for z,w in combinations(ok,2))
        assert far==(2 if name in ("parallel with tail","tree star") else 3)
        print(name, "assignments and diameter:", len(ok),far)

if __name__=="__main__":
    check_edges()
    check_arms()
