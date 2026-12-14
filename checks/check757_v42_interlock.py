"""Draft 42. An exact infinite family with mutually dependent fourteen-point blocks."""
from itertools import combinations
from math import gcd
from check757_v42_construction import M, O, covers, edges, labels

U=tuple(13*x for x in M)
V=tuple(6864+24*x for x in M)
B=tuple(sorted(set(U)|set(V)))
T=(3718,4199)
P=(101,119)

def state(S,pair):
    return int(pair[0] in S)+2*int(pair[1] in S)

def lift(mask,r,A,scale,base):
    J={base+scale*z for z in labels(A,mask)}
    if r&1:J.add(base)
    if r&2:J.add(base+scale*A[-1])
    return J

def test():
    assert len(B)==26 and B[-1]==32208 and set(U)&set(V)=={6864,13728}
    assert U[M.index(528)]==V[0] and U[-1]==V[M.index(286)]
    assert all(t in U[1:-1] for t in T)
    assert all(gcd(d,w)==1 for d,w in ((481,32208),(481,269),(18,269)))
    for A in (B,O):
        i=A[1:-1]
        assert all(v+w!=A[-1] for v in i for w in i)
        E=[labels(A,e) for e in edges(A)]
        assert all(len(set(e)&set(f))<=1 for e,f in combinations(E,2))
        D={i[0]}
        while True:
            H=D | {v for e in E if D.intersection(e) for v in e if v in i}
            if D==H:break
            D=H
        assert D==set(i)
    assert set(labels(B,e) for e in edges(B))=={
        tuple(f(z) for z in labels(M,e)) for e in edges(M)
        for f in (lambda z:13*z,lambda z:6864+24*z)}
    for j in (49,220):
        assert 269*T[1]<j*32208 and all(269*z!=j*32208 for z in B)
    assert 32208//2 not in B and T[1]<32208//2
    ob=[[99]*4 for _ in range(4)]
    bb=[[99]*4 for _ in range(4)]
    for r in range(4):
        for c in covers(O,r):
            J=lift(c,r,O,1,0)
            t=state(J,P)
            ob[r][t]=min(ob[r][t],c.bit_count())
        # The two crossing positions have the same exact selection on both sides.
        for q in range(4):
            left=(r&1)|(q&2)
            right=(q&1)|(r&2)
            R=[c for c in covers(M,right) if state(lift(c,right,M,24,6864),(6864,13728))==q]
            if not R:continue
            rr=min(c.bit_count() for c in R)
            for c in covers(M,left):
                J=lift(c,left,M,13,0)
                if state(J,(6864,13728))!=q:continue
                t=state(J,T)
                bb[r][t]=min(bb[r][t],c.bit_count()+rr)
    b=[11,9,10,8]
    assert ob==[[4-int(i==3)+int(j==3) for j in range(4)] for i in range(4)]
    assert bb==[[b[i]+int(j==3) for j in range(4)] for i in range(4)]
    assert min(b[i]+i.bit_count() for i in range(4))==10
    assert min(b[i]+int(i==3) for i in range(4))==9
    print('Crossing pair, modular assumptions, connectivity and transfers PASS')
    print('B',bb,'O',ob)
    for k,l in ((1,0),(1,1),(2,4),(3,9),(4,16),(8,64)):
        val=[j.bit_count() for j in range(4)]
        X=set()
        s,d=0,1
        for i in range(k+l):
            A,Q,cost=(B,T,bb) if i<k else (O,P,ob)
            val=[min(val[j]+cost[j][t] for j in range(4)) for t in range(4)]
            # Rescale all coordinates at each step.
            W=A[-1]
            X={x*W for x in X}|{s*W+d*z for z in A}
            s,d=s*W+d*Q[0],d*(Q[1]-Q[0])
        assert min(val)==9*k+4*l+1 and len(X)-min(val)==15*k+5*l+1
        assert len({a+b for a,b in combinations(X,2)})==len(X)*(len(X)-1)//2
        U2={2*x for x in X}
        assert sum(a+b in U2 for a,b in combinations(X,2))==len(X)-2
        print(k,l,len(X),min(val),len(X)-min(val))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    test()
