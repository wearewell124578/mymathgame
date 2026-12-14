"""Erdos #757, draft 44, sections 5-9. All inequalities use integer 6*Omega."""
from itertools import combinations, combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Use Python without -O")

def delta(n,m,c,t,loss=0):
    w,z=6*n+5*m+c-24*t,3*n+4*m+2*c-15*t
    p,d=3*n+3*m+c-13*t,n-m
    a=189*n+147*m+54*c-738*t+5*loss
    assert a==42*w-18*z-9*d+48*c+5*loss
    assert a==60*w-54*p-9*d+48*c+5*loss
    assert n==7*d-11*c+24*p-13*w
    return a,w,z,d

def f(*a):
    return delta(*a)[0]

def star(j,b=1,i=0,hit=1,loss=1):
    return f(-1-i,-j,b-1,-hit,loss)

def edge(b):
    return f(0,-1,b-1,0,1)

def lower():
    for n,d,t,v in [(3,2,1,30),(10,3,4,21),(17,4,7,12)]:
        assert delta(n,n-d,1,t)==(v,0,0,d)
    assert delta(14,12,1,6,-2)==(26,1,2,2)
    assert delta(25,23,1,11,-4)==(22,2,4,2)
    assert (60+13,420-13*9,1440-13*54,660-13*16)==(73,303,738,452)
    assert 303>4*73
    assert [((2*303+738*p-452)+72)//73 for p in (2,3)]==[23,33]
    assert 120<=54-16+9*6+(7*6-13)
    assert 120>54-16+9*5+(7*5-13)
    assert -star(1,2,0,0)==277 and -star(2,4,0,0)==316
    assert [edge(b) for b in (1,2,3)]==[-142,-88,-34]
    assert f(1,1,0,1,1)==-397
    assert min(w+15*(w<12) for w in range(200))==12
    assert 103+edge(2)<24 and 103+edge(3)==69
    assert 82+edge(3)==48<30+24
    assert 79+edge(3)==45==21+24
    assert 79+edge(3)-5<21+24
    assert 69+edge(3)<36   # 3 nonempty components cost at least 36
    print("Small components and compatibility PASS")

def numerics():
    S=32
    assert [S+f(i,0,1,0,i) for i in (1,2)]==[280,474]
    assert 474-21==453<456 and 474-397==77
    assert 474+f(-2,-2,3,0,2)<0
    assert S+star(3,6)<2*277 and S+star(3,3)==253<277
    assert S+star(3,2)==199 and 199-21==178
    assert S+f(3,1,1,1)==62 and S+f(3,1,1,1,3)==77
    assert 178+star(2,1,2,1,0)==55 and 199-144==55
    J=S+star(3)
    assert J==145 and [J+edge(i) for i in (1,2,3)]==[3,57,111]
    assert 111-2*21==69
    assert 57-30<30
    assert J+star(3,5,1)==285 and J+star(3,3,1)==177
    assert J+star(3,2,2)<0
    assert [J+star(2,b,2) for b in (1,2)]==[27,81]
    assert delta(-4,-5,0,-2)==(-15,-1,-2,1)
    assert delta(-3,-6,1,-2,2)==(91,1,-1,3)
    assert S+91==123 and 123-69==54 and 123-21==102
    assert S+f(-3,-6,0,-2,2)==69 and 69+edge(3)<36
    assert S+f(-3,-6,0,-2,1)==64
    assert S+f(-5,-6,0,-3,3)==434
    U=J+f(-3,-3,0,-2,2)
    assert U==623 and delta(-4,-6,0,-3,3)==(591,18,9,2)
    assert S+f(-4,-5,0,-2,3)==S
    T=S+f(-3,-6,1,-2,4)
    assert T==133 and T-21==112 and T-69==64
    assert 112+edge(2)==24 and 112+edge(3)==78
    assert 112+star(2,4)==534<554
    assert 112+star(2,2)==426 and 426-21==405<418
    assert 112+star(2)<378
    assert [112+star(3,b,1) for b in (1,2)]==[36,90]
    assert 90-21==69 and 90-5-21==64 and 90-2*5-21<64
    assert [107+f(-2,-3,b-1,-1,2) for b in (1,2)]==[36,90]
    assert 36-10<30
    assert T-15==118 and 118-21==97
    assert U+f(1,0,0,1,1)==79
    V=J+f(-4,-5,0,-2,2)
    assert V==140
    assert [V+edge(b) for b in (1,2,3)]==[-2,52,106]
    assert 106-24==82 and 52-21==31
    assert 52-30-5<21
    assert delta(-5,-9,1,-3,4)==(20,-2,-4,4)
    assert V+star(2,1,2)==22
    assert [V+star(3,b,1) for b in (1,2)]==[64,118]
    assert 118-5<93+21
    assert U+star(1,2,0,0)==346 and 346-287==59
    assert J+star(3,2,1)-30==93
    assert delta(-6,-7,0,-3,2)[:3]==(61,1,-1)
    assert V+star(3,4,2)==37<4*12
    assert V+star(2,2,2)==76
    assert S+f(-4,-5,0,-2,-5)<0
    assert S+f(-8,-8,0,-4)==296<316
    T=[S+f(-7,-9,b-1,-4) for b in (1,2,3)]
    assert T==[338,392,446] and T[-1]-189==257<277
    assert [T[0]+star(2,b,0,0) for b in range(1,5)]==[-140,-86,-32,22]
    assert [T[0]+star(1,b,0,0) for b in (1,2,3)]==[7,61,115]
    assert 61<64
    assert f(-3,-6,0,-2,1)==32
    assert delta(-3,-6,0,-2,-9)==(-18,0,-3,3)
    assert f(-3,-6,0,-2,-9)==-18
    print("k=7 h=8 lambda=3/2 r=5/6 integer estimates PASS", J,U,V,T)

def windows():
    # In a five-cycle one symbol must occur exactly once.
    rings=[w for w in product(range(5),repeat=5)
           if all(w[j]!=w[j-1] for j in range(5))]
    assert rings and all(any(w.count(a)==1 for a in w) for w in rings)
    def admissible(w):
        return w.count(w[2])==3 or (w.count(w[2])==2 and len(set(w))==4)
    pairs=[w for w in product(range(6),repeat=6)
           if all(w[j]!=w[j-1] for j in range(1,6))
           and admissible(w[:5]) and admissible(w[1:])]
    assert pairs and all(w[2]!=w[4] or w[2]==w[0] for w in pairs)
    print("Five-cycles and neighbouring windows PASS",len(rings),len(pairs))

def alloc(a,b):
    for S in combinations(range(4),2):
        T=set(range(4))-set(S)
        if (all(a[j] for j in S) and all(b[j] for j in T)
            and any(b[j]>=2 for j in T)):
            return True
    return False

def assignments():
    failures=[]
    count=0
    for r in (1,2):
        for q in combinations_with_replacement(range(3),3):
            a=(r,)+q
            if 3<=sum(a)<=6:
                count+=1
                b=tuple(n-x for n,x in zip((3,2,2,2),a))
                if not alloc(a,b):
                    failures.append(a)
    assert failures==[(2,1,1,1),(2,1,1,2)]
    print("Section 5.3", count, "patterns, residuals", failures)
    failures=[]
    count=0
    for r in (1,2):
        for q in combinations_with_replacement(range(3),2):
            for j in range(3):
                a=(r,)+q+(j,)
                if sum(a)<=5:
                    count+=1
                    b=tuple(n-x for n,x in zip((3,2,2,3),a))
                    if not alloc(a,b):
                        failures.append(a)
    assert failures==[(1,0,0,0),(2,0,0,0)]
    print("Section 7.3",count,"patterns, residuals",failures)

if __name__=='__main__':
    lower()
    numerics()
    assignments()
    windows()
