"""Erdos 757, v41: exact transport and finite rooted-block certificates."""
from itertools import combinations
from functools import lru_cache
from fractions import Fraction as Q
from collections import Counter, deque
from heapq import heappop, heappush

C0=Q(17,250)
C1=Q(5,72)

def flow(n,S,T,arcs):
    g=[[] for _ in range(n)]
    edges=[]
    for x,y,c,w in arcs:
        edges.append((x,len(g[x]),y,c,w))
        g[x].append([y,c,len(g[y]),w])
        g[y].append([x,0,len(g[x])-1,-w])
    p=[0]*n
    cost=0
    while True:
        d=[10**8]*n;d[S]=0;heap=[(0,S)]
        while heap:
            v,x=heappop(heap)
            if d[x]!=v:continue
            for y,c,_,w in g[x]:
                if c and v+w+p[x]-p[y]<d[y]:
                    d[y]=v+w+p[x]-p[y];heappush(heap,(d[y],y))
        if d[T]>=10**8:
            assert not any(c for _,c,_,_ in g[S])
            # Verify conservation and the cost directly on the recovered primal flow.
            delta=[0]*n
            check=0
            for x,j,y,c,w in edges:
                t=c-g[x][j][1]
                assert 0<=t<=c
                delta[x]+=t
                delta[y]-=t
                check+=w*t
            assert not any(delta[:S])
            assert delta[S]==sum(c for x,y,c,w in arcs if x==S)==-delta[T]
            assert check==cost
            return cost
        p=[x+y for x,y in zip(p,d)]
        while True:
            L=[-1]*n;L[S]=0;q=deque([S])
            while q:
                x=q.popleft()
                for y,c,_,w in g[x]:
                    if c and L[y]<0 and p[x]+w==p[y]:
                        L[y]=L[x]+1;q.append(y)
            if L[T]<0:break
            idx=[0]*n
            def push(x,b):
                if x==T:return b
                f=0
                while idx[x]<len(g[x]) and b>0:
                    e=g[x][idx[x]]
                    y,c,i,w=e
                    if c and L[y]==L[x]+1 and p[x]+w==p[y]:
                        z=push(y,min(b,c));f+=z;b-=z
                        e[1]-=z;g[y][i][1]+=z
                    if b>0:idx[x]+=1
                return f
            moved=push(S,10**60); assert moved
            cost+=moved*(p[T]-p[S])

def transport(E,X=()):
    p=Q(3,8)
    # E edges, X exposed. r = 1-p = P(root nonselected), p = P(edge seed).
    V=sorted(set(sum(E,())))
    Z=sorted(set(V)-set(X))
    m=len(E);L=1<<m;D=p.denominator;a=p.numerator;b=D-a
    B=max(m,len(Z));unit=D**B
    stars=[sum(1<<i for i,e in enumerate(E) if x in e) for x in V]
    edges=[]
    for mask in range(L):
        for i in range(m):
            if not (mask>>i&1):edges.append((mask,mask|(1<<i),unit+1,0))
        for star in stars:
            if mask&star:edges.append((mask,mask&~star,unit+1,1))
    def idmask(X):return sum(1<<i for i,e in enumerate(E) if all(x in X for x in e))
    ans=0
    for xmask in range(1<<len(X)):
        U={x for i,x in enumerate(X) if xmask>>i&1}
        f=[-a**s*b**(m-s)*D**(B-m) for s in map(int.bit_count,range(L))]
        for zmask in range(1<<len(Z)):
            A=U|{x for i,x in enumerate(Z) if zmask>>i&1}
            mask=idmask(A);s=zmask.bit_count();f[mask]+=b**s*a**(len(Z)-s)*D**(B-len(Z))
        assert sum(f)==0
        arcs=edges+[(L,i,z,0) for i,z in enumerate(f) if z>0]+[(i,L+1,-z,0) for i,z in enumerate(f) if z<0]
        cost=flow(L+2,L,L+1,arcs)
        ans+=cost*b**len(U)*a**(len(X)-len(U))
    return Q(ans,unit*D**len(X))

def expand(children):
    E=[]
    def rec(tree,x=0):
        for t in tree:
            y=len(E)+1
            E.append((x,y))
            rec(t,y)
    rec(children)
    return E

def check_trees():
    # A rooted tree is a sorted tuple of the rooted subtrees at its children.
    bad={0:{()}}
    rows=[]
    mx=0
    m=1
    while m<=max(1+mx,2*mx):
        choices={(t,) for t in bad[m-1]}
        for a in range(1,m//2+1):
            choices.update(tuple(sorted(x+y)) for x in bad[a] for y in bad[m-a])
        # Every proper rooted subforest obtained by omitting one branch
        # must be in the already computed residual list.
        known=set().union(*bad.values())
        choices={t for t in choices if all(t[:j]+t[j+1:] in known for j in range(len(t)))}
        bad[m]=set()
        for t in sorted(choices):
            E=expand(t)
            assert len(E)==m
            if transport(E,(0,))<=C0*m:
                continue
            assert transport(E)<=C0*m
            bad[m].add(t)
        if bad[m]:
            mx=m
        rows.append((m,len(choices),len(bad[m])))
        m+=1
    print("rooted trees (edges, examined, left):",rows,flush=True)
    assert mx==6

def check_cycles():
    def path(n):return [(i,i+1) for i in range(n)]
    for n in range(3,12):
        if n==4:continue
        assert transport(path(n-1)+[(n-1,0)])<=n*C0
    for n in (7,8,9):
        assert transport(path(n),(0,n))<=n*C0+Q(1,10)
    assert transport(path(6),(0,))<=6*C0
    for n in (5,7,8):
        assert transport(path(n))<=n*C0-Q(1,10)
    for n in range(12,18):
        assert any(n-a-b>=0 and (n-a-b)%6==0 for a in (7,8,9) for b in (5,7,8))
    print("cycles and path ends OK",flush=True)

O=(0,49,75,83,98,101,117,119,121,159,269)
M=(0,136,200,243,246,249,272,286,298,323,400,528,596,1056)
def H(A):
    raw=[(A.index(x),A.index((x+y)//2),A.index(y)) for x,y in combinations(A,2) if (x+y)%2==0 and (x+y)//2 in A]
    I=[z for _,z,_ in raw]
    R=sorted(set(range(len(A)))-set(I))
    L=I+R
    E=tuple(tuple(L.index(x) for x in e) for e in raw)
    assert len(set(I))==len(I) and R==[0,len(A)-1]
    assert all(len({abs(x-y) for x,y in combinations(F,2)})>=5 for F in combinations(A,4))
    return E,len(I),len(R),tuple(A[j] for j in L)
@lru_cache(None)
def hit(E):
    if not E:return (0,)
    T={c|1<<x for x in E[0] for c in hit(tuple(e for e in E if x not in e))}
    return tuple(sorted(c for c in T if all(c&t!=t for t in T if t!=c)))

class Proof:
    def __init__(self,A):
        self.E,self.m,self.d,self.labels=H(A)
        self.n=n=len(A)
        self.covers={}
        self.bits=[[i for i in range(n) if z>>i&1] for z in range(1<<n)]
    def opts(self,mask):
        try:return self.covers[mask]
        except KeyError:
            G=tuple(e for e in self.E if not any(mask>>x&1 for x in e))
            C=hit(G)
            assert all(all(any(z>>x&1 for x in e) for e in G) for z in C)
            self.covers[mask]=C;return C
    def trial(self,Y,z,beta):
        # Exact mixture. Indices at zero prices are deleted before this test.
        n,m,d=self.n,self.m,self.d
        Pmask=((1<<m)-1)^Y^z
        private=self.bits[Pmask]
        ports=self.bits[Y]
        k=len(ports)
        h=max(k,d); D=8**h
        F=[3**s*5**(k-s)*8**(h-k) for s in map(int.bit_count,range(1<<k))]
        G=[3**s*5**(d-s)*8**(h-d) for s in map(int.bit_count,range(1<<d))]
        assert sum(F)==D==sum(G)
        Xs=[sum(1<<v for j,v in enumerate(ports) if a>>j&1) for a in range(1<<k)]
        rows=[(i,j,self.opts(z|x|(j<<m))) for i,x in enumerate(Xs) for j in range(1<<d)]
        tot=0
        freq=[0]*n
        union=set().union(*(row[2] for row in rows))
        for t in range(1,25):
            w=[8*D]*n
            for j in private:
                w[j]=max(0,min(8*D,8*D+8*freq[j]-3*(t-1)*D))
            if t==1:
                cost={c:(c.bit_count(),c) for c in union}
            else:
                cost={c:(sum(w[j] for j in self.bits[c]),c) for c in union}
            out=[(i,j,min(C,key=cost.__getitem__)) for i,j,C in rows]
            X0=[0]*len(F);Y0=[0]*len(G)
            for i,j,c in out:
                X0[i]+=cost[c][0]*G[j]
                Y0[j]+=cost[c][0]*F[i]
            f=F[:];g=G[:]
            out.sort(key=lambda X:cost[X[2]][0]*D-X0[X[0]]-Y0[X[1]])
            for i,j,c in out:
                u=min(f[i],g[j]);f[i]-=u;g[j]-=u
                if not u:continue
                tot+=u*(c&~Pmask).bit_count()
                for v in self.bits[c&Pmask]:
                    freq[v]+=u
            assert not any(f) and not any(g)
            loss=tot+sum(max(0,v-3*t*D//8) for v in freq)
            if loss*beta.denominator<=beta.numerator*(m-z.bit_count())*D*t:
                return t
        raise AssertionError((m,ports,self.bits[z],beta))

def check_templates(A):
    H0=Proof(A)
    m=H0.m
    interior=(1<<m)-1
    triple={sum(1<<i for i in e) for e in H0.E if max(e)<m}
    special=0 if A!=O else sum(1<<H0.labels.index(x) for x in (101,119))
    # All active maximal sets of <=3 ports. Fewer ports are recovered
    # by treating extra ports as isolated old vertices.
    count=Counter()
    rounds=0
    for z in range(1<<m):
        active=H0.bits[interior^z]
        k=min(3,len(active))
        tests={sum(1<<i for i in Y) for Y in combinations(active,k)}
        if len(active)==3 and (interior^z) in triple:
            tests={(interior^z)^(1<<i) for i in active}
        for y in sorted(tests):
            if z and y in triple:continue
            beta=C1 if not z and special and y&special==special else C0
            t=H0.trial(y,z,beta)
            count[(beta,bool(z))]+=1
            rounds=max(rounds,t)
    print("template",m,"checks",dict(count),"max rounds",rounds,flush=True)
    # Exact local inequalities for the O-chain and for the obstruction.
    def covered(S):
        return all(any(S>>i&1 for i in e) for e in H0.E)
    if A==O:
        assert not any(sum(i>=m for i in e)==2 for e in H0.E)
        for S in range(1<<len(A)):
            if covered(S):
                assert (S&interior).bit_count()>=4+int(S&special==special)-int((S>>m)==3)
        U=O[1:-1]
        assert all((x+y)%269 for x in U for y in U)
        assert all(x+y-z in (0,269) or (x+y-z)%269
                   for x in U for y in U for z in U)
    if A==M:
        marks=sum(1<<i for i in (9,10,11))
        assert tuple(H0.labels[i] for i in H0.bits[marks])==(323,286,400)
        assert marks not in triple
        for S in range(1<<len(A)):
            if covered(S):
                assert S.bit_count()>=6+int(S&marks==marks)
    return H0

if __name__=="__main__":
    assert C0+Q(3,8)==Q(443,1000)
    assert C1+Q(3,8)==Q(4,9)
    assert C1-C0==Q(13,9000)
    p=Q(71,200)
    assert Q(1,3)-3*p*p+p**3<0<Q(2,3)-2*p+p**3
    check_trees()
    check_cycles()
    check_templates(O)
    check_templates(M)
    print("all exact checks passed")
