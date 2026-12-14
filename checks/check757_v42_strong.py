"""Numerical block filters in the 47-point argument. They do not prove realizability."""
from itertools import combinations_with_replacement as multisets, combinations
from finite757_v15 import O, copies, sidon, dynamic, exact_tau
from math import comb
assert __debug__

def blocks():
    for n in range(3,51):
        for d in range(2,min(6,n-1)+1):
            for t in range(1,n+1):
                w=11*n-5*d+1-24*t
                z=7*n-4*d+2-15*t
                g=59*n-24*d-129*t
                if min(g,w,z)<0:continue
                if w==0 and (z!=0 or n not in (3,10,17)):continue
                if w==1 and (n,z)!=(14,2):continue
                if (w,z)==(2,4) and n!=25:continue
                if (n,d,t)==(43,3,19):continue
                yield n,d,g
def sizes(N,D,G,ks=(1,2,3)):
    pool=[b for b in blocks() if all(a<=b for a,b in zip(b,(N,D,G)))]
    return {tuple(b[0] for b in p) for k in ks if k<=D//2
            for p in multisets(pool,k) if tuple(map(sum,zip(*p)))==(N,D,G)}
cases=[
 ((48,5,3),set()),
 ((50,4,16,(2,)),{(3,47),(14,36),(25,25)}),
 ((46,5,14),{(10,36)}),
 ((42,6,12),{(17,25),(3,3,36),(3,14,25),(14,14,14)}),
 ((40,6,23,(2,)),{(3,37),(10,30),(14,26),(15,25),(17,23)}),
 ((39,4,12),{(3,36),(14,25)}),
 ((44,5,25,(2,)),{(3,41),(10,34),(14,30),(19,25),(8,36)})]
for data,expected in cases:
    result=sizes(*data)
    print(data,sorted(result))
    assert result==expected,(data,result^expected)
def g(n,m,t):return 35*n+24*m-129*t
for n,m,t,goal in [(47,45,21,16),(46,42,20,38),(43,39,18,119),(42,37,18,36),
                   (44,39,19,25),(39,37,17,60),(40,36,17,71)]:
    assert g(n,m,t)==goal
assert 3*47-3*45==6 and 6*5==30 and 6*4==24 and 3*(44-39)==10+5
assert 555790*47+80000*2-4000*47>26000000
assert (31*47+77)//57==26 and 9*26<5*47<=9*27
B=copies([O]*5)
A=sorted(set().union(*B))
assert len(A)==47
count=0
for a,b,c,d in combinations(A,4):
    assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
    count+=1
assert count==comb(47,4)
S=dynamic(B)
assert len(S)==len(set(S))==27 and set(S)<=set(A) and sidon(S)
assert exact_tau(A)[0]==20
print('47-point upper witness:',count,'quadruples, h=27. Block filters passed.')

# Simultaneous deletions. In D there are at most 15 edges.
assert (35*30+24*27)//129==13 and (35*20+24*18)//129==8
assert g(17,15,7)==52<59 and 13+7<21
assert (6*30+5*27+1-24*13,3*30+4*27+2-15*13)==(4,5)
stats=[]
for a in range(17):
    for b in range(25):
        c1=48-3*a-2*b
        c0=33-a-b-c1
        if c1<0 or not 0<=c0<=15:continue
        assert 2*a+b<=30
        if a==15:
            assert (b,c1,c0)==(0,3,15)
        else:
            stats.append(3*a+b)
assert max(stats)==44 and comb(6,2)*16-4*max(stats)==64
for k in range(1,7):
    n,m,t=47-3*k,45-6*k,21-2*k
    assert g(n,m,t)==16+9*k<129
    for i in range(g(n,m,t)//35+1):
        for c in range(1,(n-i-m)//2+1):
            assert 6*(n-i)+5*m+c-24*t==3+c-6*i
            z=3*(n-i)+4*m+2*c-15*t
            assert z==6-3*k+2*c-3*i
            if k==2:assert (n,m,t,i)==(41,33,17,0)
            if k==3 and z>=0:assert 2+i<=c<=5
print('Simultaneous deletions: at least 64 pairs. Any feasible triple disconnects.')
