"""Erdos 757, draft 20. Run with assertions enabled. No imports from prior drafts."""
from functools import cache
from itertools import product,combinations

def states():
    # (g(a),g(b),g(ab)), lower bound on credited potential, cost lost in projection
    return [((1,1,2),2,0),((1,1,1),3,3),((1,0,1),6,4),((0,1,1),6,4),
            ((0,0,1),8,8),((0,0,0),10,8)]

def cuts():
    S=states()
    expected={(a,b,c) for a,b in product(range(2),repeat=2) for c in range(3)
              if max(a,b)<=c<=min(a,b)+1}
    assert {x for x,_,_ in S}==expected
    remain=[]
    for x,dx,ex in S:
        for y,dy,ey in S:
            r=max([0]+[a+b-i for a,b,i in zip(x,y,(1,1,2))])
            assert dx+dy-8+9*r>=3
            for u,v in product(range(dx,16),range(dy,16)):
                if u+v-8+9*r>=8:continue
                # A marked vertex in each exclusive side
                if r==0:
                    if u<(6 if min(x[:2]) else 8):continue
                    if v<(6 if min(y[:2]) else 8):continue
                    assert (x==(1,1,1) and u>=6) or (y==(1,1,1) and v>=6)
                else:
                    assert r==1 and min(x[:2]+y[:2])==1
                    # Both sides must fail compatibility with some mark
                    if min(u,v)<3:continue
                    remain.append((x,y,u,v,r))
    assert len(remain)==3 and all(a[2:]==(3,3,1) for a in remain)
    print('crossing tests',remain)
    # Two singletons each have two of the four labels. The third block gets
    # two copies of any absent label. Verify a K2,2 is forced.
    E=set(range(4))
    for a,b in product(combinations(E,2),repeat=2):
        nodes=[(u,j) for u in E for j in range(2-int(u in a)-int(u in b))]
        conflict={frozenset((x,y)) for x,y in combinations(nodes,2) if x[0]!=y[0]
                  and any(i!=j and {i,j,x[0],y[0]}==E for i,j in product(a,b))}
        assert len(nodes)==4
        assert any(all(frozenset((x,y)) in conflict for x in A for y in set(nodes)-set(A))
                   for A in combinations(nodes,2))

@cache
def blocks(n,m,t,k,wlimit):
 if k==0:
  return [()] if n==m==t==0 else []
 if k==1:
  w=6*n+5*m+1-24*t
  return [((n,m,t,w),)] if n>=m+2 and m>=1 and 1<=t<=m and 0<=w<=wlimit and 3*n+4*m+2>=15*t and 3*n+3*m+1>=13*t else []
 return [((a,b,c,w),)+R for a in range(3,n//k+1) for b in range(1,min(a-2,m)+1) for c in [(6*a+5*b+1)//24] for w in [6*a+5*b+1-24*c] if blocks(a,b,c,1,wlimit) for R in blocks(n-a,m-b,t-c,k-1,wlimit-w) if R[0][0]>=a]

@cache
def cap(n,m,t):
 w=6*n+5*m+1-24*t
 assert 0<=w<=2
 if m==1:return 1 # in descendants
 best=1 if w<=1 else 3*(n-m)//4
 for j,i in [(3,1),(4,0)]:
  for k in range(1,j):
   a=w+18-5*j-6*i+k-1
   if not 0<=a<=2:continue
   for B in blocks(n-1-i,m-j,t-1,k,2):
    vals=[cap(x,y,z) for x,y,z,_ in B]
    q=sum(h[0]==3 for h in B)
    best=max(best,i+sum(vals)-(max(0,q-1) if j==4 and k==3 else 0))
 return best

def cases(k,d,need=1):
    for b in range(max(0,22-k),(k+1)//2+1):
        n=k+b
        for target,w0 in ((2,0),(3,0),(6,10),(8,13)):
            D=target-need
            D-=(D-4*n)%9
            w=(n+8*D+3-15*d)//3
            if w>=w0 and 8*D>=32*b-13*k+9*d-9:
                yield (k,d,b,D,w,target)

def limits():
    ex=[]
    for k in range(16,45):
        for d in range(k//8+1,(45*k+705)//489+1):
            ex.extend(cases(k,d))
    assert 489*45>8*(45*45+705)
    assert len(ex)==10
    print('strictly below 7/8',ex)
    for p,q,L,r in [(22,23,11,1),(31,32,35,4)]:
        a=88*r*q-(163*p-148*q)*L
        stop=27*L*q//a+2
        assert a>0
        gaps=[]
        for k in range(16,stop+1):
            for m in range(0,p*(k-2)//q+1):
                if (163*m-148*k+323)//88*L>r*(k-2):
                    need=r*(k-2)//L+1
                    gaps.append((k,m,need))
                    ex.extend(cases(k,k-m,need))
        print('ratio',p,q,gaps)
        assert gaps==([(23,20,2)] if q==23 else [(63,59,7),(98,93,11)])
    print('extra cases',ex[10:])
    assert len(ex)==12
    for k,d,b,D,w,t in ex:
        n=k+b
        assert 3*w==n+8*D+3-15*d
        if t==3:
            assert w<=2 and cap(n,n-d,(4*n-D)//9)<b
        else:
            assert t==8 and w in (13,15)
            # Both private, or a nonadjacent pair
            assert cap(n+1,n+1-d,(4*n-D)//9+1)<b-1
            # If an original vertex is mandatory it has degree >=2.
            for j in range(2,4):
                for i in range(2*j+1):
                    for c in range(0,2*j-i+1):
                        R=w-6-5*j-6*i+c-1
                        if R<0:continue
                        assert R<=2
                        for B in blocks(n-1-i,n-d-j,(4*n-D)//9,c,2):
                            assert i+sum(cap(x,y,z) if y>1 else 3 for x,y,z,_ in B)<b
    for n,d,t,l in [(32,3,14,5),(34,3,15,2),(41,4,18,3),(89,4,40,5)]:
        assert cap(n,n-d,t)==l
        print('leaf cap',n,d,t,l)
    assert blocks(30,26,13,2,2)==[((3,1,1,0),(27,25,12,0))]
    assert cap(27,25,12)==1

if __name__=='__main__':
    cuts()
    limits()
    print('v20 PASS')
