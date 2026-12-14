"""Exact examples and obstruction for draft 22. May be run separately.
Use python examples757_v22.py 12 to print an integer realization with 12 rings.
"""
from check757_v22 import C,Q,ap,verify,read_file
from collections import Counter
from math import gcd
import sys

G9=[(0,4,6),(1,4,7),(2,5,6),(3,5,7),(6,7,8)]
p9=[0]*16
for s,u in {3:3,4:2,8:2,13:1,14:1}.items():p9[s]=u

E9=[sum(1<<i for i in e) for e in G9]
def omega(t):
    a,b,c,d,x,y,u,v,w=[(t>>i)&1 for i in range(9)]
    return 8*x+3*y+9*(u+v)+5*w-4*x*(a+b)-2*y*(u+v)+y*w-3*w*(u+v)+8*a*b*y+a*b*w

def obstruction():
    points=[3,-30,-6,24,4,10,2,38,74]
    assert ap(points)==G9
    assert [x%3 for x in points]==[0,0,0,0,1,1,2,2,2]
    verify([9],4,[],[],{(0,s):Q(w) for s,w in enumerate(p9) if w},base=True)
    allowed=[t for t in range(512) if p9[t%16] and all(t&e for e in E9)]
    assert len(allowed)==92
    low=[min(omega(t) for t in allowed if t%16==s) for s,w in enumerate(p9) if w]
    assert low==[18,17,17,9,9]
    assert 18*3+17*4+9*2==140
    assert (8+3+18+5)*4-4*2-2*2+3-3*2+8*2+2==139
    print('five new points',len(allowed),'outcomes, 140 > 139')

def tile():
    X=read_file('tiles22.json')[0][1]
    assert X==[143,0,226,166,124,162,62,106,114,98,134]
    H=ap(X)
    Z=X[2:]
    assert len({z%143 for z in [0]+Z})==10
    assert [(x,y) for x in Z for y in Z if x<=y and (x+y)%143==0]==[(124,162)]
    assert {(x+y-z)//143 for x in Z for y in Z for z in Z if not (x+y-z)%143}=={0,2}
    costs=[]
    for t in range(16):
        c=min(s.bit_count() for s in range(t,2048,16)
              if all(any(s>>i&1 for i in e) for e in H))
        costs.append(c)
        assert c==4+int(bool(t&3))+int((t&12)==12)
    print('tile exact costs',costs)

A=[4,0,8,9,14,7]
M=[0,1,2,4]
def build(s):
    assert s>=0
    V=A.copy()
    prev=M
    E=ap(A)
    for _ in range(s):
        idx=list(range(len(V),len(V)+4))
        Y=[sum(2**(3-j)*V[prev[(i+j)%4]] for j in range(4)) for i in range(4)]
        assert gcd(15,Y[0])==1
        V=[x*15 for x in V]+Y
        for i,b in enumerate(prev):
            E.append((b,*sorted([idx[i],idx[(i+1)%4]])))
        prev=idx
    pairs={V[a]+V[b]:(a,b) for a,b in C(range(len(V)),2)}
    assert len(V)==len(set(V))==4*s+6
    assert len(pairs)==len(V)*(len(V)-1)//2
    assert set(E)=={tuple(sorted((i,*pairs[2*x]))) for i,x in enumerate(V) if 2*x in pairs}
    assert Counter(Counter(x for e in E for x in e).values())==Counter([2]*6+[3]*(4*s))
    return V,E

def rings():
    H=[sum(1<<i for i in e) for e in ap(A)]
    assert len(H)==4 and sum(2**(3-j)*A[M[j]] for j in range(4))==62
    from itertools import combinations_with_replacement
    pairs=list(combinations_with_replacement((0,1,2,4,8),2))
    assert {(p,q) for p,q in C(pairs,2) if (sum(p)-sum(q))%15==0}=={
             ((0,(2*j)%15),(j,j)) for j in (1,2,4,8)}
    c=[999]*16
    for s in range(64):
        if all(s&e for e in H):
            b=sum(1<<i for i,j in enumerate(M) if (s>>j)&1)
            c[b]=min(c[b],s.bit_count())
    def step(c):
        return [t.bit_count()+min(c[a] for a in range(16)
                  if all(a>>i&1 or t>>i&1 or t>>((i+1)%4)&1 for i in range(4))) for t in range(16)]
    L=[c]
    for j in range(9):L.append(step(L[-1]))
    assert [min(c) for c in L]==[2+3*i//2 for i in range(10)]
    assert L[9]==[a+12 for a in L[1]]
    for j in [0,1,2,3,4,10,40,100]:
        V,E=build(j)
        if j<=3:
            assert all(sum(set(e)<=set(S) for e in E)<9 for S in C(range(len(V)),11))
            assert all(len({abs(V[x]-V[y]) for x,y in C(S,2)})>=5
                       for S in C(range(len(V)),4))
    print('ring recurrence', [min(c) for c in L], 'PASS')

def run():
    obstruction()
    tile()
    rings()

if __name__=='__main__':
    run()
    if len(sys.argv)>1:
        s=int(sys.argv[1])
        V,E=build(s)
        print("n m h",len(V),len(E),len(V)-2-3*s//2)
        print(V)
        print(E)
