"""Two-row terminal obstruction, arithmetic and local restoration only."""
from itertools import permutations
def f38(n):
    if n==0:return 0
    if n==3:return 2
    return (70*n+50+128)//129
assert all(9*f38(n)>=5*n for n in range(44))
assert [n for n in range(52) if 4*n%9==1]==[7,16,25,34,43]
for n,m,t,g in [(28,24,12,8),(35,30,15,10),(39,35,17,12)]:
    assert 35*n+24*m-129*t==g
    assert 35*(n-8)+24*(m-12)-129*(t-5)==g+77<129
    assert 35*(n-8)+24*(m-12)-129*(t-4)<0
    assert (t-5)+4==t-1
# x,y hit the P_i and Q_j arms; the original H cover hits Q_i,P_j.
for i,j,k in permutations(range(3)):
    arms=set(range(6)); paid={i,j+3}; restored={k,k+3}
    assert arms==paid|restored|{i+3,j}
    assert len(restored&{0,1,2})==len(restored&{3,4,5})==1
assert 89<35+70 and 89<2*59 and 89<94
assert 89-83==6 and 3*2==4+1+1
# Coefficients of n,d,tau,c=1 for raw Phi and g.
raw=(166,-73,-363,12)
g=(59,-24,-129,0)
assert tuple(43*x-121*y for x,y in zip(raw,g))==(-1,-235,0,516)
assert 89-59==30 and -235*4+516+121*30==3206<43*75
assert -4*35-3*24+129==-83
assert 4-4+3>=3
for w_edge in ['wzh','wef']:
    assert all(set(e)&set('abw') for e in ['hab','zea','zfb',w_edge])
print("Signal D=1: residues, all six diagonal restorations, degree deficits, Phi and both last edge placements PASS")
