"""Direct verification of the examples in Erdos #757 v18, Python 3.10+.
Eleven-point pattern and map from anonymous submission 7bkzb8,
https://www.erdosproblemaday.com/submission/7bkzb8, as in v15.
"""
from itertools import combinations, combinations_with_replacement
from math import comb
from sys import argv
from finite757_v15 import copies, dynamic, exact_tau, O
if not __debug__:raise RuntimeError('Run without -O')

for n,h,m,template in [(40,23,37,[(1,2,5)]+[O]*4),(64,36,62,[O[:-1]]+[O]*6)]:
    blocks=copies(template)
    V=sorted(set().union(*blocks))
    assert len(V)==n
    count=0
    for a,b,c,d in combinations(V,4):
        assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
        count+=1
    assert count==comb(n,4)
    assert exact_tau(V)==(n-h,m)
    # Separate check via layer states, followed by a global Sidon test.
    T=sorted(dynamic(blocks))
    assert set(T)<=set(V) and len(T)==len(set(T))==h
    sums={a+b for a,b in combinations_with_replacement(T,2)}
    assert len(sums)==h*(h+1)//2
    assert 13*n+9==24*(h-1)+1
    assert (20*n+14+36)//37==h-1
    print('n',n,'quadruples',count,'APs',m,'tau',n-h,'h',h,'sums',len(sums))
    if '--show' in argv:
        print('A =',V)
        print('Sidon =',T)
print('finite witnesses PASS')
