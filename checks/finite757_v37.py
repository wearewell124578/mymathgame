"""Direct verification of the examples in Erdos #757 v37, Python 3.10+.
Eleven-point pattern and map from anonymous submission 7bkzb8,
https://www.erdosproblemaday.com/submission/7bkzb8, as in v15.
"""
from itertools import combinations, combinations_with_replacement
from math import comb
from sys import argv
from finite757_v15 import copies, dynamic, exact_tau, O
if not __debug__:raise RuntimeError('Run without -O')

for n,h,m,template in [
        (27,16,23,[(0,1,2,3,5,6,7,9,10)]+[O]*2),
        (51,29,47,[(1,3,5,7,9,10)]+[O]*5),
        (62,35,59,[(1,2,3,4,5,6,7,8)]+[O]*6),
        (75,42,73,[(3,5,7)]+[O]*8)]:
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
    assert n==62 or 13*n+9==24*(h-1)
    assert (83*n+57+152)//153==h
    assert count=={27:17550,51:249900,62:557845,75:1215450}[n]
    print('n',n,'quadruples',count,'APs',m,'tau',n-h,'h',h,'sums',len(sums))
    if '--show' in argv:
        print('A =',V)
        print('Sidon =',T)
print('finite witnesses PASS')
