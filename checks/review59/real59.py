from base59 import *
from fractions import Fraction

def rref(rows):
    mat=[list(map(Fraction,row)) for row in rows]
    piv=[]
    for j in range(len(mat[0])):
        h=len(piv)
        b=next((i for i in range(h,len(mat)) if mat[i][j]),None)
        if b is None:continue
        mat[h],mat[b]=mat[b],mat[h]
        v=mat[h][j]
        mat[h]=[z/v for z in mat[h]]
        for i in range(len(mat)):
            if i!=h and mat[i][j]:
                mat[i]=[x-mat[i][j]*y for x,y in zip(mat[i],mat[h])]
        piv.append(j)
    return mat,piv

def forbidden(E):
    n=len(vertices(E))
    assert vertices(E)==set(range(n)) and n==len(E)+2 and linear(E)
    assert all(len(W)>=3 for W,A in interfaces(E))
    ct=Counter()
    for mids in product(*E):
        if len(set(mids))!=len(E):continue
        ct['choices']+=1
        mat,piv=rref([[-2 if i==m else int(i in e) for i in range(n)] for e,m in zip(E,mids)])
        free=[i for i in range(n) if i not in piv]
        coords=[tuple(-mat[piv.index(i)][j] if i in piv else int(i==j) for j in free)
                for i in range(n)]
        if len(set(coords))<n:
            ct['equal coordinates']+=1
            continue
        sums=Counter(tuple(x+y for x,y in zip(coords[i],coords[j]))
                     for i in range(n) for j in range(i+1))
        collisions=sum(a*(a-1)//2 for a in sums.values())
        assert collisions>len(E)
        ct['extra sums']+=1
    return dict(ct)

def h8():
    assert critical(H8) and tau(H8)==4 and linear(H8)
    assert all(any({a,b}<=s for s in opt(H8)) for a,b in combinations(range(8),2))
    assert all(hasF(tuple(f for f in H8 if f!=e)) for e in H8)
    count=Counter()
    for p,q in combinations(H8,2):
        R=tuple(f for f in H8 if f not in (p,q))
        if p&q:
            assert hasF(R)
            count['F']+=1
        else:
            assert config(R,8) and not hasF(R)
            count['Q8']+=1
    assert count=={'F':24,'Q8':4}
    return dict(count)

def repair():
    for T in Tens:
        assert sparse(T) and not hasF(T) and not any(config(A,8) for A in combinations(T,6))
    K=Tens[0]
    for B in subs({0,1,2}):
        actual=min(len(B|C) for C in opt(K) if True) # Upper bound; check exactly below.
        t=min(len(C) for C in subs(vertices(K)) if B<=C and covers(K,C))
        assert t==4+int(0 in B and bool(B&{1,2}))
        assert actual>=t

if __name__=='__main__':
    print('F',forbidden(F))
    print('Q8',forbidden(Q8))
    print('H8* after deleting 2 edges',h8())
    repair()
    print('repair profiles checked')
