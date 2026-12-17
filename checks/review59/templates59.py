from base59 import *

def verify_templates():
    assert not any(len(W)<3 for W,A in interfaces(F))
    for i,(K,T) in enumerate(zip(Ks,Tens),1):
        D=deg(K)
        S=frozenset(range(3,10))
        L=frozenset(x for x in S if D[x]==2)
        assert all(len(e)==3 and max(D[x] for x in e)==3 for e in K if 1 in e or 2 in e)
        assert len(L)==5 and D[3]==3 and linear(K)
        assert tau(K)==3 and not critical(K)
        cuts=[tuple(A) for W,A in interfaces(K) if len(W)<=2]
        assert set(cuts)=={K[:1],K[1:2]}
        for (f,) in cuts:
            W=f&vertices(tuple(g for g in K if g!=f))
            assert len(W)==2 and max(D[t] for t in W)==3
        assert D[1]==D[2]==1 and not any({1,2}<=e for e in K)
        C=sols(K,3,S)
        for B in subs((1,2)):
            assert cost(K,{1,2},B)==(2 if len(B)==2 else 3)
        assert all(not covers(K,{1,2,3,x}) for x in S if x!=3)
        for x in L:
            assert any(x in c for c in C)
        for q in combinations(L,3):
            assert any(len(c&set(q))>=2 for c in C)
            assert any(set(q)<=c for c in sols(K,4,S))
        bad=[set(q) for q in combinations(L,2) if not any(set(q)<=c for c in C)]
        for q in bad:
            assert any(covers(K,{b,x}|q) for b in (1,2) for x in S-q)
        for A,B in combinations(combinations(L,2),2):
            if set(A).isdisjoint(B):
                assert any(any({a,b}<=c for c in C) for a,b in product(A,B))
        for x in L:
            assert sum(x in q for q in bad)<=2
        table=[]
        for p,q in combinations(sorted(L),2):
            if not nonadj(K,p,q): continue
            for s in sorted(L-{p,q}):
                if any(s in c and ({p,q}&c) for c in C): continue
                table.append((10*p+q,s))
                for b in (1,2):
                    assert any(covers(K,c|{b}) and s in c and ({p,q}&c)
                               for c in map(set,combinations(S,3)))
        assert table==[[(56,8),(57,9),(69,7),(78,6)],[(47,8),(57,9)]][i-1]
        assert tau(T)==4 and critical(T) and sparse(T) and not hasF(T)
        assert [x for x,d in deg(T).items() if d==1]==[0]
        assert all(cost(T,{0,1},B)+len(B)==4+(len(B)==2) for B in subs({0,1}))
        assert all(len(W)>=3 or A in (K[:1],K[1:2]) for W,A in interfaces(K))
        for w in (1,2):
            U=ext(K,w)
            a,b=next(e-{w} for e in K if w in e)
            assert tau(U)==3 and len(vertices(U))==8 and not hasF(U)
            assert any(3-w in c for c in opt(U))
            assert any({a,b}<=c for c in opt(U)) or all(
                any(y in c and c & {a,b} for c in opt(U))
                for y in vertices(U)-{a,b} if deg(U)[y]<=2)
        print('template',i,'internal triples',len(C),'bad pairs',sorted(sorted(q) for q in bad),
              'two external edges',table)
def fourteen():
    # Q has one leaf r. Recover J by adding one member a with two links
    # and the arms uar,vbr and zuv. In particular b is untouched by the links.
    for i,Q in enumerate(Tens,1):
        n=Counter()
        r=0
        a,u,v,z=range(10,14)
        V=sorted(x for x,d in deg(Q).items() if d==2)
        for b in V:
            if not nonadj(Q,b,r): continue
            for links in combinations([q for q in combinations(set(V)-{b},2) if nonadj(Q,*q)],2):
                if set.intersection(*map(set,links)): continue
                J=Q+tuple(frozenset(e) for e in
                          [(a,*p) for p in links]+[(u,a,r),(v,b,r),(z,u,v)])
                assert linear(J) and max(deg(J).values())<=3 and len(vertices(J))==14
                n['linear']+=1
                if tau(J)!=6: continue
                n['tau6']+=1
                if hasF(J): continue
                n['Ffree']+=1
                assert not critical(J)
        assert n['linear']==[95,94][i-1] and not n['tau6']
        print('14-point extensions of type',i,dict(n))
if __name__=='__main__':
    verify_templates()
    fourteen()
