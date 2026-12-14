"""Exact check of the negative prices for unmatched stars. No packages."""
from fractions import Fraction as F
from itertools import combinations,product
from typing import NamedTuple

if not __debug__:
    raise SystemExit("Do not disable assertions")

I,O,L = (1,0,0),(0,1,0),(0,0,1)
ZERO,CAP = (0,0,0),(1,1,2)
def add(*xs):
    return tuple(map(sum,zip(*xs)))

def flip(x):
    return x[1],x[0],x[2]

def times(q,x):
    return tuple(q*t for t in x)

A,B = add(I,O,L),add(O,L)

class Role(NamedTuple):
    name:str
    used:tuple
    mass:tuple
    quad:F
    linear:int
    price:int

    def soft(self,x):
        return self.quad*x*x+self.linear*x

def roles():
    yield Role("N",ZERO,ZERO,1,0,0)
    for k,P in enumerate((0,956,658,389)):
        if k:
            for occupied in combinations((I,O,L),k):
                for z in occupied:
                    yield Role("G"+str(k),add(*occupied),times(F(7,4),z),1,0,P)
    for z in I,O,L:
        yield Role("D",CAP,times(2,z),1,0,248)
    for n,z,u,p in [
        ("UA",A,1,-213),("UB",B,1,-330),
        ("UL",L,-2,-389),("UO",O,-2,-389),
        ("VA",A,0,-227),("VB",B,0,-392),
        ("VL",L,0,-289),("VO",O,0,-251)]:
        yield Role(n,z,ZERO,1,u,p)
    def pair(n,z,w,p):
        return Role(n,z,w,F(1,2),{"AC":0,"BB":0,"BC":1,"CC":2}[n[:2]],p)
    yield pair("ACa",A,B,-24)
    yield pair("ACb",B,B,182)
    yield pair("ACB",B,times(2,I),513)
    yield pair("BCa",A,B,38)
    yield pair("BCb",B,B,237)
    yield pair("BCI",A,times(2,I),444)
    yield pair("CCa",A,B,100)
    yield pair("CCb",B,B,299)
    for z in O,L:
        yield pair("ACC",z,times(2,z),591)
        yield pair("BBA",A,add(I,z),389)
        yield pair("BBC",z,z,337)
        yield pair("BCA",A,times(2,z),389)
        yield pair("BCC",z,times(2,z),715)
        yield pair("BC0",z,ZERO,227)

def allowed(r,s):
    r,s = sorted((r,s))
    if r[0] in "UV" and s[0] in "UV":
        return (r,s) in {("UL","VO"),("VL","VL")}
    if r in ("VO","VL") or s in ("VO","VL"):
        return False
    if s in ("UB","VB") and r in ("ACB","ACb","BCb","CCb"):
        return False
    if s=="UL" and r in ("BCa","CCa"):
        return False
    return True

def conflict(a,b):
    return sum(a)*sum(b)-sum(x*y for x,y in zip(a,b))

def check_edges():
    rows = list(roles())
    seen=set()
    excess=[]
    for r,s in product(rows,repeat=2):
        if not allowed(r.name,s.name):
            continue
        U=add(r.used,flip(s.used))
        M=tuple(c-u for c,u in zip(CAP,U))
        if min(M)<0:
            continue
        D,E=r.mass,flip(s.mass)
        x,y,l=M
        H=conflict(D,E)+conflict(add(D,E),M)+x*y+l*(x+y)
        S=r.soft(y+l+E[1]+E[2])+s.soft(x+l+D[0]+D[2])
        odd=351 if {r.name,s.name}=={"UL","ACa"} else 0
        diff=62*S+96*H-r.price-s.price-399*sum(M)-odd
        assert diff<=0,(r,s,M,diff)
        excess.append(diff)
        seen.add((r.name,s.name))
    assert {a for a,b in seen}=={r.name for r in rows}
    assert max(excess)==0
    print("Roles, name pairs, cases, maximum excess:",len(rows),len(seen),len(excess),max(excess))
    assert 96*2<=399 # a free slot on an internal edge

def check_bundles():
    p={r.name:r.price for r in roles()}
    for names,w,count,offset in [
        ("UA UB UL",0,1,62),("UA UB UO",0,1,62),
        ("VA VB VL",0,1,0),("VA VB VO",0,1,0),
        ("G2 G2 G2",F(7,4),1,0),("G1 G2 G3",F(7,4),1,0),
        ("D D D",2,2,0),("ACa ACb ACB ACC",2,2,0),
        ("BBA BBC BBA BBC",2,2,0),("BCa BCb BCI BC0",2,2,0),
        ("BCa BCb BCA BCC",2,2,0),("CCa CCb CCa CCb",2,2,0)]:
        total=offset+sum(p[z] for z in names.split())
        target=48*(36*w-w*w-18*count)-6*count
        assert total<=target,(names,total,target)
        if names.startswith("ACa"):
            assert target-total==262 and 2*(target-total)>=351
        print(names,total,target)
    assert 399*6==48*(36*2-4-18)-6
    assert 124==4*(48-17) and 6793==4*48*36-17*7
    assert 6793**2-4*124*(4*48*486)==-137903
    assert F(1,4)-F(1,2*2592)-F(399,64*81)==F(14,81)
    assert F(1,18)+F(1,2592)+F(399,64)*F(6,243)==F(17,81)

if __name__=="__main__":
    check_edges()
    check_bundles()
