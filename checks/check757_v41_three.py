"""Local parameters and exact restoration cost for three disjoint degree-four vertices."""
from itertools import product
from collections import Counter
assert __debug__
def stats(n,m,t):
    g=35*n+24*m-129*t
    w=6*n+5*m+1-24*t
    z=3*n+4*m+2-15*t
    return g,w,z
for d in (5,6):
    n=7*d;m=n-d;t=3*d
    assert stats(n,m,t)==(2*d,1,2)
    # Delete the degree-three centre and the isolated edge.
    N=n-4;M=m-4;T=t-2
    assert stats(N,M,T)==(2*d+22,5,4)
    assert 2*d+22+22<70
    g=stats(N-1,M-2,T-1)[0]
    assert g==2*d+68 and g<=80 and g-70<=10
    # Reinsert a new edge with a fresh vertex and the other two contacts.
    assert stats(N,M-1,T)==(g-70,0,0)
    assert N>17
    # Two distinct leaf edges meeting in a single contact.
    assert stats(N-3,M-2,T-1)==(2*d-2,1,2)
    print("A, C, Y, K and intersecting leaves:",n,N,N-1,N,N-3)
arms=[x for x in product((5,6),repeat=3) if sum(x)<=15]
assert arms==[(5,5,5)]
cnt=Counter()
for a,b,x,y,z in product((0,1),repeat=5):
    cost=min(v+i+j+k for v,i,j,k in product((0,1),repeat=4)
             if i+j+k and v+a+b and v+i+x and v+j+y and v+k+z)
    q=int((a or b) and x+y+z>=2)
    assert cost==2-q
    cnt[cost]+=1
assert cnt=={1:12,2:20}
assert 9*2+35*3+3*4==3*45
print("All 32 boundary choices and the degree counts PASS",cnt)
