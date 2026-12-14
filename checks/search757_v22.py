"""Optional search tool. NumPy is used only to propose rational certificates.
All accepted results are tested by the exact verifier. An unsuccessful numerical
search has no mathematical implication. Run python search757_v22.py OUTPUT_DIR
with a new directory name. The distributed tables are never overwritten.
"""
from check757_v22 import cases,verify,read_file,ap
from small757_v22 import sm
from pathlib import Path
from math import lcm
import sys
import numpy as np, json
from fractions import Fraction as Q
from itertools import product,combinations as C
def solve(p,k,G,E,seed=42,base=0,zz=None):
    rand=np.random.default_rng(seed)
    scale=sum(p)/9
    states=[s for s,v in enumerate(p) if v]
    mass=np.array([p[s]/scale for s in states])
    z=[(s,t) for s in states for t in range(1<<k)
       if all(t&e or s>>i&1 for i,e in enumerate(G)) and all(t&e for e in E)]
    if zz is not None:z=zz
    n=len(z)
    a=np.array([[float(s==u) for u,t in z] for s in states])
    b=np.array([[float(t>>i&1) for s,t in z] for i in range(k)])
    rows=[];cuts=[]
    def bound(u,r):
        rows.append(np.append(u,r))
    def eq(u,r):
        bound(u,r);bound(-u,-r)
    for u,v in zip(a,mass):eq(u,v)
    for i in range(k):
        eq(b[i],4)
        cuts.append((b[i],4,1,0))
        cuts.append((1-b[i],3,1,0))
        
    for i,j in C(range(k),2):
        q=b[i]*b[j]
        bound(-q,-1);bound(q,3)
        cuts.append((b[i]+b[j]-2*q,4,2,q))
        cuts.append(((1-b[i])*(1-b[j]),4,-2,-q))
        cuts.append((1-q,4,2,0))
    for i,j,l in C(range(k),3):
        h=b[i]+b[j]+b[l]
        bound(-1.0*(h>=2),-2)
        bound(1.0*(h==3),2)
        bound(1.0*(h==0),3)
    sizes=[0.5 if i<2*k else [0.5,0.25,0.75][(i-2*k)%3] for i in range(len(cuts))]
    c=[np.append(rand.uniform(1,2,n),0)]
    D=np.array(c+rows)
    B=list(range(n,n+len(rows)));N=list(range(n))
    for it in range(2800):
        y=D[1:,-1]
        i=(y*rand.uniform(.96,1,len(y))).argmin()+1
        if D[i,-1]>-1e-8:
            vals=np.zeros(n+len(B))
            vals[B]=y;x=vals[:n]
            new=[]
            if not base:
                for ci,(event,sz,low,extra) in enumerate(cuts):
                    v=(a@(event*x))/mass
                    zeta=sizes[ci]
                    take=(v<zeta)
                    w=take@a*event+extra
                    rhs=low+zeta*(sum(mass[take])-sz)
                    if w@x<rhs-1e-7:
                        new.append(np.append(-w,-rhs))
            if not new:return it,{(s,t):Q(float(x[j])).limit_denominator(500000) for j,(s,t) in enumerate(z) if x[j]>1e-7}
            add=np.array(new)
            for j,u in enumerate(B):
                if u<n:
                    add[:,-1]-=add[:,u]*D[j+1,-1]
            R=np.zeros((len(new),n+1))
            R[:,-1]=add[:,-1]
            for j,u in enumerate(N):
                if u<n:R[:,j]=add[:,u]
            for j,u in enumerate(B):
                if u<n:R[:,:n]-=add[:,u,None]*D[j+1,:n]
            D=np.vstack((D,R))
            B+=list(range(n+len(B),n+len(B)+len(new)))
            continue
        R=D[i,:n];feas=R< -1e-8
        if not feas.any():return -it,None
        ratios=np.where(feas,-D[0,:n]/np.where(feas,R,1.0),np.inf)
        j=ratios.argmin()
        piv=D[i,j]
        u=D[:,j].copy()
        D[i,j]=1
        D[i]/=piv
        pivotrow=D[i].copy()
        D[:,j]=0
        D[i]=0
        u[i]=-1
        D-=u[:,None]*pivotrow
        B[i-1],N[j]=N[j],B[i-1]
    return -10000,None

def compress(sol):
    l=lcm(*(v.denominator for v in sol.values()))
    return [l]+[[s,t,int(w*l)] for (s,t),w in sorted(sol.items())]

def find(p,k,G,E,old=0,full=(),base=False,seeds=range(42,55)):
    zz=None
    if full:
        zz=[(s,t) for s,v in enumerate(p) if v for t in range(1<<k)
            if all((s|(t<<old))&e for e in full)]
    for sd in seeds:
        _,sol=solve(p,k,G,E,seed=sd,base=base,zz=zz)
        if sol is None:continue
        try:verify(p,k,G,E,sol,base)
        except ValueError:continue
        if any(not ((s|(t<<old))&e) for s,t in sol for e in full):continue
        return compress(sol)
    raise RuntimeError("No exact certificate found in this run")
def main(folder):
    folder.mkdir(exist_ok=False)
    def save(name,data):
        with (folder/(name+'.json')).open('x',encoding='ascii') as f:
            json.dump(data,f,separators=(',',':'))
        print('generated',name,len(data),flush=True)
    save('fringe22',[[name,p,find(p,4,G,E)] for name,p,G,E in cases()])
    result=[]
    for i,X,_ in read_file('tiles22.json'):
        A=X if i<2 else X[9:]+X[:9]
        full=[sum(1<<x for x in e) for e in ap(A)]
        result.append([i,X,[find(p,9,[],[],2,full,seeds=[44,42,64,19,108,158,209,2026,1597])
                           for p in ([2,3,3,1],[4,1,1,3])]])
    save('tiles22',result)
    for n in (8,9,10):
        result=[]
        for F in sm(n):
            masks=[sum(1<<i for i in e) for e in F]
            result.append([F,find([9],n,[],masks,base=True,seeds=[42,346,201,4,228,1597])])
        save('cr'+str(n),result)
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Usage: python search757_v22.py OUTPUT_DIR')
    main(Path(sys.argv[1]))
