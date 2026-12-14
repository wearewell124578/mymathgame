"""Draft 39. Integer checks for joint withdrawals. Standard Python 3.10+."""
from itertools import combinations_with_replacement, product, permutations
from fractions import Fraction as F
from typing import NamedTuple

if not __debug__:
    raise SystemExit("Run without -O")

# Index r=0..3: clock weight rates[r]/100, adjusted soft factor mult[r]/2000
rates = (125, 150, 175, 200)
mult = (1976, 1971, 1966, 1961)
theta = [
    [[34940,2733],[35158,2747],[35377,2761],[35597,2775]],
    [[35058,2727],[35277,2740],[35498,2754],[35719,2768]],
    [[35177,2720],[35398,2734],[35621,2748],[35844,2762]],
    [[35298,2713],[35521,2727],[35745,2741],[35970,2755]]
  ]

def clocks():
    for i,j in product(range(4),repeat=2):
        a,b = rates[i],rates[j]
        k,u = theta[i][j]
        m,s,t = 100000,1800,1620000
        A,B = m-k,-(2*s+b)*m+k*(a+b)
        P = m*((u-s)**2*(u-b)+t*(u-a))-k*u*(u-a)*(u-b)
        dP = m*(2*(u-s)*(u-b)+(u-s)**2+t)-k*((u-a)*(u-b)+u*(2*u-a-b))
        L = A*(2*u+s)+B
        assert 0 < k < m//2 and L>0 and 4*L*P>dP**2
        assert 30*(200000-k-theta[j][i][0])<=mult[i]*mult[j]
        assert 2*mult[i]*mult[j]>=6_000_000
    print("Ordered clock pairs:",len(rates)**2)

# Integer prices, in units of 1/64000
price = {
    "N":0, "R":399900, "HA":346886, "HR":402104, "PA":164631, "PB":310503, "PC":650088,
    "D":246114, "G1":539292, "G2":652445, "G3":346130,
    "H1":1040638, "H2":443494, "H3":346130,
    "UA":-232910, "UB":-352218, "UL":-310871, "UO":-316006,
    "VA":-276836, "VB":-396144, "VL":-290364, "VO":-260979,
    "ACa":70281, "ACb":198826, "ACB":514875, "ACC":643607, "Odd":214266,
    "BBA":381279, "BBC":338365, "BC0":280075, "BCA":381279, "BCC":736458,
    "BCI":454509, "BCa":50483, "BCb":252263, "CCa":128134, "CCb":329762,
    "XPA":563611, "XPC":399894, "XUA":280626, "XUC":229062,
    "YPB":227477, "YPC":650088, "YUA":-269825, "YUB":-349633,
    "WPB":872548, "WPC":399894, "WUA":-121162, "WUB":-82942,
    "ZPA":520576, "ZPC":399894, "ZUA":-121162, "ZUB":-82942,
    "ZVA":-151926, "ZVB":-113706
}
# Hard masses in units of 1/40. Soft masses in units of 1/80000.
# k/2 is the quadratic coefficient. b/80000 is the linear coefficient.
I,O,L = (1,0,0),(0,1,0),(0,0,1)
A,B,CAP,ZERO = (1,1,1),(0,1,1),(1,1,2),(0,0,0)
points=(I,O,L)
h,gamma=56000,50*mult[0]

def add(*xs):
    return tuple(map(sum,zip(*xs)))
def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))
def flip(x):
    return x[1],x[0],x[2]
def times(c,x):
    return tuple(c*a for a in x)
def diff(x,y):
    return sum(x)*sum(y)-sum(a*b for a,b in zip(x,y))

class Role(NamedTuple):
    n: str
    U: tuple
    D: tuple = ZERO
    r: int = 3
    k: int = 2
    b: int = 0
    @property
    def d(self):
        return times(mult[self.r],self.D)

def roots():
    yield Role("N",ZERO)
    for i in points:
        M=sub(A,i)
        for j in points:
            if j!=i:
                yield Role("G2",add(i,j),times(70,i),2)
        yield Role("H1" if i==I else "G1",i,times(70,i),2)
        yield Role("G3",A,times(70,i),2)
        yield Role("H2",M,times(35,M),2)
        yield Role("H3",A,times(35,M),2)
        yield Role("D",CAP,times(80,i))
    for n,U,k in (("A",A,1),("B",B,1),("L",L,-2),("O",O,-2)):
        yield Role("U"+n,U,b=k*h)
        yield Role("V"+n,U)
    def pair(n,U,D,b=0,r=3):
        return Role(n,U,D,r,1,b)
    yield pair("ACa",A,times(40,B))
    yield pair("ACb",B,times(40,B))
    yield pair("ACB",B,times(80,I))
    yield pair("BCa",A,times(40,B),gamma)
    yield pair("BCb",B,times(40,B),gamma)
    yield pair("BCI",A,times(80,I),gamma)
    yield pair("CCa",A,times(40,B),2*gamma)
    yield pair("CCb",B,times(40,B),2*gamma)
    for c in (O,L):
        yield pair("ACC",c,times(80,c))
        yield pair("BBA",A,times(40,add(I,c)))
        yield pair("BBC",c,times(40,c))
        yield pair("BCA",A,times(80,c),gamma)
        yield pair("BCC",c,times(80,c),gamma)
        yield pair("BC0",c,ZERO,gamma)
        yield pair("XUA",A,times(40,add(I,c)))
        yield pair("XUC",c,times(40,c))
    for n,U in (("A",A),("B",B)):
        yield pair("ZV"+n,U,times(20,B),20*mult[3])
        yield pair("ZU"+n,U,times(20,B),40*mult[3])
        yield pair("WU"+n,U,times(20,B),40*mult[3])
        yield pair("YU"+n,U,times(5,B),6*mult[0],0)

def tokens():
    for i in points:
        M=sub(A,i)
        yield Role("R",i,times(40,i))
        yield Role("HR",i,times(40,i),1)
        yield Role("PA",A,times(25,M),0)
        yield Role("PB",M,times(25,M),0)
        yield Role("PC",i,times(50,i),0)
        yield Role("XPA",A,times(40,M))
        yield Role("XPC",i,times(40,i))
        yield Role("ZPA",A,add(times(40,i),times(20,M)))
        yield Role("ZPC",i,times(40,i))
        yield Role("YPC",i,times(50,i),0)
        yield Role("WPC",i,times(40,i))
        for j in points:
            if j!=i:
                yield Role("YPB",M,add(times(34,j),times(6,sub(M,j))),0)
                yield Role("WPB",M,add(times(40,j),times(20,M)))
    yield Role("HA",A,times(20,A),1)

unpaired=lambda n:n[0] in "UV"
left=lambda n:n[0] in "UVWXYZ"
viaC={"UL","UO","VL","VO","XUC"}
viaB={"UB","VB","YUB","WUB","ZUB","ZVB"}
earlyB={"ACB","ACb","BCb","CCb"}

def allow(r,s):
    i,j=r.n,s.n
    if unpaired(i) and unpaired(j):
        return sorted((i,j)) in (["UL","VO"],["VL","VL"])
    if {i,j}&{"VL","VO"}:return False
    if i in viaB and j in earlyB or j in viaB and i in earlyB:return False
    if "UL" in {i,j} and {i,j}&{"BCa","CCa"}:return False
    if left(i) and left(j):
        return i in viaC and j in viaC and L in (r.U,s.U)
    return True

def fills(free,all_tokens,start=0):
    if not sum(free):
        yield ()
        return
    for idx in range(start,len(all_tokens)):
        m=all_tokens[idx]
        rest=sub(free,m.U)
        if min(rest)>=0:
            for others in fills(rest,all_tokens,idx):
                yield (m,)+others

def edges():
    root=list(roots())
    tok=list(tokens())
    # Penalties in true units, independent of rounding
    fees={"none":F(0),"X":F(13,4),"Z":F(5),"L":F(10,3)}
    stats={key:[] for key in fees}
    for r,s in combinations_with_replacement(root,2):
        i,j=r.n,s.n
        if not allow(r,s):continue
        free=sub(CAP,add(r.U,flip(s.U)))
        if min(free)<0:continue
        for z in fills(free,tok):
            ns={v.n for v in z}
            kind="none"
            if ns&{"PB","YPB","WPB"}:
                if {i,j}&viaB:
                    kind="X"
                if unpaired(i) and unpaired(j):
                    kind="Z"
                if kind!="none" and "PB" not in ns:
                    continue # failed B contact reserves this P as a plain single
            if "UL" in {i,j} and "PA" in ns:kind="L"
            masses=[r.D,flip(s.D)]+[v.D for v in z]
            hard=sum(diff(p,q) for m,p in enumerate(masses) for q in masses[:m])
            x,y,l=add(ZERO,*(v.d for v in z))
            X=y+l+s.d[0]+s.d[2]
            Y=x+l+r.d[0]+r.d[2]
            bill=price[i]+price[j]+sum(price[v.n] for v in z)
            if {i,j}=={"UL","ACa"}:bill+=price["Odd"]
            cost=r.k*X**2+s.k*Y**2+2*(r.b*X+s.b*Y)+12_000_000*hard
            excess=F(cost-200_000*bill,2*80000**2)
            assert excess<=fees[kind], (i,j,z,excess,fees[kind])
            stats[kind].append(excess)
    for z in tok:
        if sum(z.U)==1:
            assert sum(z.d)<=gamma and 4800*sum(z.D)<=price[z.n]
    print("Root roles and external marks:",len(root),len(tok))
    for k,a in stats.items():
        print("Edge cases",k,len(a),"largest excess",max(a))
    assert len(stats["none"])==15086

def bundles():
    def check(names,a,k=1,b=0,odd=False):
        # a = 4 * clock weight
        bill=sum(price[n] for n in names.split())
        budget=3000*(144*a-a*a-288*k)-600*k
        margin=(budget-bill)*200000-2*b*b-(100000*price["Odd"] if odd else 0)
        assert margin>=0, (names,margin)
        return margin
    margins=[check("R R R R R R",8),check("HA HR HR HR",6),check("PA PB PC",5)]
    for n in ("G1 G2 G3","H1 H2 H3","G2 G2 G2"):
        margins.append(check(n,7))
    for n in ("D D D","BBA BBC BBA BBC","BCa BCb BCI BC0",
              "BCa BCb BCA BCC","CCa CCb CCa CCb"):
        margins.append(check(n,8,2))
    margins.extend([check("ACa ACb ACB ACC",8,2,0,True),
                    check("UA UB UL",0,1,h),check("UA UB UO",0,1,h),
                    check("VA VB VL",0),check("VA VB VO",0),
                    check("XUA XUC XPA XPC",8,2,40*mult[3]),
                    check("WUA WUB WPB WPC",8,2,60*mult[3]),
                    check("YUA YUB YPB YPC",5,2,50*mult[0]),
                    check("ZUA ZUB ZVA ZVB ZPA ZPC",8,3),
                    check("ZVA ZVB ZVA ZVB ZPA ZPC",8,3)])
    print("Bundles and smallest margin numerator:",len(margins),min(margins))
    p=F(price["R"],64000*243)
    g=F(1,18)+F(600,64000*243)
    assert 2*g-F(1,9)==F(1,12960)
    assert F(5,18)-g/2-3*p==F(14,81)
    assert g+6*p==F(17,81)
    assert [x*2916/243 for x in [F(13,4),F(5),F(10,3)]]==[39,60,40]

def local_safety():
    """All single-vertex incidence patterns subject to degree and linearity.
    -2 means the edge misses x; -1 means it contains x but no arm uses p_x.
    A nonnegative index is the unique arm on that edge that uses p_x.
    """
    for typ,states in (("P",((-2,0,1,2),(-2,-1,0,1),(-2,-1,2))),
                       ("H",((-2,0,1,2),(-2,-1,0),(-2,-1,1),(-2,-1,2)))):
        count=0
        for pattern in product(*states):
            at=[i for i,u in enumerate(pattern) if u!=-2]
            if len(at)>3 or (typ=="P" and len(at)==3):
                continue
            marks=[u for u in pattern if u>=0]
            if len(set(marks))!=len(marks):
                continue
            if typ=="P":
                choices=[(i,1-i,2) for i in (0,1)]
                pred=len(at)<2 or (pattern[2]==2)
            else:
                choices=[(i,)+tuple(-3 if j==i else j for j in range(3))
                         for i in range(3)]
                pred=sum(u==-1 for u in pattern[1:])<=(0 not in at)
            actual=all(sum(choice[i]!=-3 for i in at)<=1 or
                       any(choice[i]==pattern[i] for i in at) for choice in choices)
            assert pred==actual,(typ,pattern,pred,actual)
            count+=1
        print("Local safety patterns",typ,count)

def mixed():
    """Generate the four prescriptions from the actual arm pairings.
    Work on distinct external endpoints. Actual coincidences require the
    supplementary safety test stated in the theorem.
    """
    pset={0,1,2}  # I,O,L as viewed from the first root
    pairs=[(i,j) for i in pset for j in pset if i<j]
    half=F(1,2)
    valid=set(roots())|set(tokens())
    counts={k:0 for k in "XYWZ"}

    def check(kind,arms,choices,names,r,limits):
        # arms indexed first by P, then by one or two bad stars
        vals={edge:[0]*3 for edge in names}
        occ={edge:[0]*3 for edge in names}
        cap=[0,0,0]
        for centre in arms:
            assert len(centre)==3
            for arm in centre:
                assert len(arm)==2
                for edge,i in arm:
                    if edge=="e":cap[i]+=1
                    else:occ[edge][i]+=1
        assert tuple(cap)==CAP
        lost=[F(0),F(0)]
        assert sum(b[0] for b in choices)==1
        for prob,k,picks in choices:
            chosen=set(picks)
            assert len(chosen)==len(picks)
            assert all(chosen.intersection(arm) for c in arms[:k] for arm in c)
            assert k-(len(chosen)-len({edge for edge,i in chosen}))==1
            # Local safety for separated external endpoints.
            assert any(e=="e" for e,i in chosen)
            for t,(a,b) in enumerate((("a","b"),("f","g"))):
                if t==1 and len(arms)==2:
                    a=b="absent"
                marked=("e",t) in chosen or (a,0) in chosen or (b,0) in chosen
                if not marked:
                    assert not any(e in (a,b) for e,i in chosen)
                    lost[t]+=prob
            for edge,i in chosen:
                if edge!="e":
                    vals[edge][i]+=prob*F(rates[r],100)*40
        for edge,n in names.items():
            a=Role(n,tuple(occ[edge]),tuple(vals[edge]),r,
                   1 if edge in "abfg" else 2,
                   limits[edge in "fg"]*mult[r] if edge in "abfg" else 0)
            assert a in valid,a
        assert all(lost[i]*F(rates[r],100)*40<=limits[i] for i in (0,1))
        counts[kind]+=1

    def star(a,b,order,tail):
        return [((a,order[i]),(b,i+1)) for i in range(2)]+[((a,0),tail)]
    def sp(a,b,order,i):
        return [(a,order[i]),(b,2-i)]
    def pgroup(a,b,c,k,order):
        other=sorted(pset-{k})
        return [((a,other[i]),(b,order[i])) for i in range(2)]+[((a,k),c)]

    for so in permutations((1,2)):
        for c,k,j in product((1,2),pset,pset):
            for bo in permutations((0,2)):
                u=star("a","e",so,("b",c))
                p=pgroup("x","e",("y",j),k,bo)
                q1=[("e",0),("e",2),("a",so[0]),("b",c),("x",k)]
                q2=[("e",1),("e",2),("a",0),p[bo.index(0)][0],("y",j)]
                check("X",[p,u],[(half,2,q1),(half,2,q2)],
                      dict(a="XUA",b="XUC",x="XPA",y="XPC"),3,(0,40))
        for k,j,pa in product(pset,pset,pairs):
            for bo in permutations(pa):
                u=star("a","b",so,("e",2))
                p=pgroup("e","x",("y",j),k,bo)
                choices=[]
                for i in (0,1):
                    both=[("e",0),("e",2)]+sp("a","b",so,i)
                    alone=[p[i][0],p[1-i][1],("y",j)]
                    if k==1:
                        choices.extend([(F(1,10),2,both+[("y",j)]),
                                        (F((17,3)[i],25),1,alone)])
                    else:
                        extra=p[sorted(pset-{k}).index(1)][1]
                        choices.extend([(F(1,4),2,both+[extra]),(F(1,4),1,alone)])
                if k==1:
                    check("Y",[p,u],choices,dict(a="YUA",b="YUB",x="YPB",y="YPC"),0,(6,50))
                else:
                    check("W",[p,u],choices,dict(a="WUA",b="WUB",x="WPB",y="WPC"),3,(40,60))
        for to,k,j,(cv,cw) in product(permutations((1,2)),pset,pset,((2,0),(2,2))):
            avail=[0,1,2,2]
            avail.remove(cv)
            avail.remove(cw)
            for bo in permutations(avail):
                u=star("a","b",so,("e",cv))
                v=star("f","g",to,("e",cw))
                p=pgroup("x","e",("y",j),k,bo)
                choices=[]
                for i in (0,1):
                    choices.append((F(1,4),1,[p[i][0],p[1-i][1],("y",j)]))
                    for l in (0,1):
                        picks=[("e",0),("e",1),("e",2),("x",k)]
                        choices.append((F(1,8),3,picks+sp("a","b",so,i)+sp("f","g",to,l)))
                name="ZU" if cw==0 else "ZV"
                check("Z",[p,u,v],choices,dict(a=name+"A",b=name+"B",
                      f="ZVA",g="ZVB",x="ZPA",y="ZPC"),3,(40 if cw==0 else 20,20))
    print("Mixed arm pairings:",counts)

if __name__=="__main__":
    clocks()
    local_safety()
    mixed()
    edges()
    bundles()
