"""Erdos #757 v17, n=53. Integers only. Run with --show for both sets.
The eleven coordinates and affine embedding are from anonymous submission
7bkzb8, https://www.erdosproblemaday.com/submission/7bkzb8, as in v15.
"""
from itertools import combinations, combinations_with_replacement
from math import comb
from sys import argv
from finite757_v15 import copies, dynamic, exact_tau, O

def verify():
    if not __debug__:raise RuntimeError("Run without -O")
    blocks=copies([O[2:10]]+[O]*5)
    points=sorted(set().union(*blocks))
    n=len(points)
    assert n==53
    checks=0
    for a,b,c,d in combinations(points,4):
        assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
        checks+=1
    assert checks==comb(n,4)==292825
    witness=sorted(dynamic(blocks))
    tau,m=exact_tau(points)
    assert (tau,m)==(23,50)
    assert len(witness)==len(set(witness))==n-tau==30
    assert set(witness)<=set(points)
    sums=list(a+b for a,b in combinations_with_replacement(witness,2))
    assert len(set(sums))==len(sums)==465
    assert 27*n+19==50*29 and 20*n+14==37*29+1
    print('n',n,'quadruples',checks,'APs',m,'tau',tau,'h',len(witness),'sums',len(sums))
    if '--show' in argv:
        print('A =',points)
        print('Sidon =',witness)
    print('finite witness PASS')

if __name__=='__main__':verify()
