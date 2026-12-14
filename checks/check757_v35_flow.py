"""Exact local discharging certificates for the two selection bounds in v35."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement as multisets
from collections import Counter

KEY=[(t,a) for a in range(4) for t in range(a,7-a)]
P=dict(zip(KEY,[0,-196,-440,-936,-1560,-2280,-3096,-317,-440,-551,-964,-1528,-629,-793,-1061,-1246]))
Q=dict(zip(KEY,[0,588,-114,-1314,-3124,-5154,-7794,-2052,-2754,-107,-236,-7794,-2130,-1152,-1032,-4410]))

def states():
    # q_i is the number of first-round declarations on edge i.
    for q in multisets(range(4),3):
        rem=tuple(3-sum(q)+t for t in q)
        if min(rem)<0: continue
        options=[[(a,b) for a in range(m+1) for b in range(m+1-a)] for m in rem]
        for x in product(*options):
            # At i use x[i][0] original slots to pair with a declaration
            # received on i+1, and x[i][1] to pair with one on i+2.
            u=tuple(x[i-1][0]+x[i-2][1] for i in range(3))
            if max(u)>3:continue
            y=tuple(q[i]+x[i-1][1]+x[i-2][0] for i in range(3))
            for a in product(*(range(qi+1) for qi in q)):
                for b in product(*(range(t,7-t) for t in u)):
                    yield tuple(sorted(zip(y,a,b,u)))

def checks():
    unique=set(states())
    n=0
    peaks=[-10**9,-10**9]
    for row in unique:
        y,a,b,u=zip(*row)
        out=sum(y);inc=sum(b)
        p=sum(P[i,j]-P[k,l] for i,j,k,l in row)
        q=sum(Q[i,j]-Q[k,l] for i,j,k,l in row)
        lo=[out-i-l for i,j,k,l in row]
        assert min(lo)>=0 and max(lo)<=3
        # F in the text is multiaffine in the three alpha coordinates.
        # It suffices to check all endpoints of their intervals.
        for A in product(*[sorted({z,3}) for z in lo]):
            r=[A[i]+b[i]+y[i]-out for i in range(3)]
            assert min(r)>=0
            val4=sum(4*r[i]*r[i-1]+6*y[i]*A[i]+3*y[i]*b[i] for i in range(3))
            n+=1
            # Integer scales 48 and 240, respectively.
            margin1=12*val4-264*sum(A)-p
            assert margin1<=0,(A,row,margin1,val4,p)
            peaks[0]=max(peaks[0],margin1)
            if A==(3,3,3):
                bound=9018+1440*(inc-out)+2640*sum(a)+q
                margin2=60*val4-bound
                assert margin2<=0,(A,row,margin2,val4,q)
                peaks[1]=max(peaks[1],margin2)
    assert len(unique)==60114 and n==240132
    assert peaks==[0,0]
    print('Local flows',len(unique),'interval vertices',n)
    assert F(3,2)*F(5,4)*F(3,2)+F(4509,480)==F(1953,160)
    assert F(12)/(6+F(1953,20))==F(80,691)
    assert F(80,691)-F(1,9)==F(29,6219)
    assert (6+F(1953,20)+11*F(87,220))==108
    assert F(3,2)/(66+F(3,2))==F(1,45)
    # General difference after clearing denominators is (m-h)*(h+3).
    for m in range(1,100):
        for h in range(m+1):
            assert F(3*m-h,2*m*(m+1))>=F(3,2*m+h+3)
    print('Prices and constants verified')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions')
    checks()
