"""New finite bound and a 73-point extremizer, Erdos #757 v39. Python 3.10+.
Base set and affine map from anonymous submission 7bkzb8, as in v15.
The script verifies the arithmetic and upper witness, not the inductive lower bound.
"""
from itertools import combinations, combinations_with_replacement
from fractions import Fraction as Q
from math import comb
import json, sys
from finite757_v15 import copies, dynamic, exact_tau, O
if not __debug__: raise RuntimeError('Run without -O')

def ceil(a,b):
    return (a+b-1)//b

def lo(n,num,add,den):
    return 2 if n==3 else ceil(num*n+add,den)

def arithmetic():
    assert Q(407,750)-Q(70,129)==Q(1,32250)
    assert Q(197,363)-Q(407,750)==Q(1,30250)
    assert Q(197,363)-Q(70,129)==Q(1,15609)
    p,q,r=(70,50,129),(407,291,750),(197,140,363)
    for w in (q,r):
        assert next(i for i in range(1,1000) if lo(i,*w)>lo(i,*p))==73
        assert lo(73,*w)==41 and lo(73,*p)==40
        assert next(i for i in range(1,1000) if 9*lo(i,*w)<5*i)==47
    for n in range(1,200):
        for m in range(1,n):
            for tau in (1,m,n//2):
                d=n-m
                W=6*n+5*m+1-24*tau
                Z=3*n+4*m+2-15*tau
                a=35*W-6*Z
                b=17*W-3*Z+1
                assert 750*(n-tau)-407*n==a+151*d-23
                assert 363*(n-tau)-197*n==b+73*d-12
                assert 407*n+279*m-1500*tau==2*a+23*(d-2)
                assert 198*n+134*m-726*tau==2*b+12*(d-2)
    assert 2*11+1500-407-4*279<0
    assert 2*5+726-198-4*134==2
    assert all(2 < 12*(5-2*c) for c in (1,2))
    assert 35-6*2==23 and 17-3*2+1==12
    assert 2*3*2==12 and 3*2==6
    assert (407*73+291)-40*750==2
    assert (197*73+140)-40*363==1
    print('First gain over v38 at 73. First n not ruled out for equal weights: 47.')

def witness():
    blocks=copies([O[:-1]]+[O]*7)
    A=sorted(set().union(*blocks))
    assert len(A)==73 and all(type(x) is int for x in A)
    assert all(len(set(x)&set(y))==2 for x,y in zip(blocks,blocks[1:]))
    checks=0
    for a,b,c,d in combinations(A,4):
        assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
        checks+=1
    assert checks==comb(73,4)==1088430
    ap=[(a,b,c) for a,b,c in combinations(A,3) if a+c==2*b]
    tau,m=exact_tau(A)
    assert (tau,m)==(32,71) and len(ap)==m
    S=sorted(dynamic(blocks))
    assert set(S)<=set(A) and len(set(S))==len(S)==len(A)-tau==41
    assert len({x+y for x,y in combinations_with_replacement(S,2)})==861
    C=sorted(set(A)-set(S))
    assert all(set(e)&set(C) for e in ap)
    assert len(C)==32
    # Decimal strings make every coordinate exact in JavaScript as well.
    def strings(L): return list(map(str,L))
    obj=dict(A=strings(A),sidon=strings(S),cover=strings(C),
             AP_indices_zero_based=[[A.index(x) for x in e] for e in ap])
    if '--json' in sys.argv:
        print(json.dumps(obj,indent=2))
        return
    from pathlib import Path
    out=Path(__file__).with_name('Erdos757_73.json')
    if out.exists(): assert json.loads(out.read_text(encoding='utf-8'))==obj
    if '--show' in sys.argv:
        print('A =',A)
        print('Sidon =',S)
        print('cover =',C)
    print('PASS n=73 quadruples=1088430 AP=71 tau=32 h=41 sums=861')

if __name__=='__main__':
    if '--json' not in sys.argv: arithmetic()
    witness()
