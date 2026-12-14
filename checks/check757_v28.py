"""Erdos #757, draft 28. Python >=3.10. Exact checks, no external packages."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import lcm

if not __debug__:
    raise SystemExit("Run without -O.")


def triples(a):
    """Check all unordered pairs of distinct entries and linearity. Keep the midpoint first."""
    idx = {x: i for i, x in enumerate(a)}
    assert len(idx) == len(a)
    seen = set()
    E, pairs = set(), set()
    for i, j in combinations(range(len(a)), 2):
        t = a[i]+a[j]
        assert t not in seen
        seen.add(t)
        if t % 2 or t//2 not in idx:
            continue
        v = idx[t//2]
        assert v not in (i, j)
        E.add((v, i, j))
        for p in combinations(sorted((i, j, v)), 2):
            assert p not in pairs
            pairs.add(p)
    return E


def weights(a):
    """Solve the midpoint system on non-roots by Gauss-Jordan elimination."""
    E = triples(a)
    e = {v: (x, y) for v,x,y in E}
    assert len(e) == len(E)
    n = len(a)
    roots = [i for i in range(n) if i not in e]
    inside = sorted(e)
    m = len(inside)
    z = []
    for i in inside:
        x,y = e[i]
        z.append([F(2*(i==v)-(v in (x,y))) for v in inside]+[F(v in (x,y)) for v in roots])
    for i in range(m):
        j = next(j for j in range(i,m) if z[j][i])
        z[i], z[j] = z[j], z[i]
        z[i] = [x/z[i][i] for x in z[i]]
        for j in range(m):
            if i != j and z[j][i]:
                z[j] = [x-z[j][i]*y for x,y in zip(z[j],z[i])]
    W = {r: [F(r==v) for v in roots] for r in roots}
    for i, row in zip(inside, z):
        W[i] = row[m:]
    assert all(min(W[i])>=0 and sum(W[i])==1 for i in W)
    assert all(sum(w*a[j] for w,j in zip(W[i], roots))==a[i] for i in W)
    Q = lcm(*(w.denominator for row in W.values() for w in row))
    assert Q <= 2**m
    return roots, [[int(w*Q) for w in W[i]] for i in range(n)], Q, E


def expected(E, idx):
    return {(idx[v],min(idx[x],idx[y]),max(idx[x],idx[y])) for v,x,y in E}



def lift(a, chosen):
    """chosen is an ordered triple of original vertex indices. Return a legal integer model."""
    roots, W, Q, E = weights(a)
    assert len(set(chosen)) == len(chosen) == 3 and set(chosen) <= set(roots)
    base = 2*Q+1
    X = []
    edges = set()
    index = {}
    hits = {}
    free = 9
    for r in range(6):
        z = []
        for x in roots:
            if x not in chosen:
                h = free
                free += 1
            elif r < 3:
                h = 3*r+(chosen.index(x)-r)%3
            else:
                j = r-3
                h = 3*((chosen.index(x)-j-1)%3)+j
            z.append(base**h)
        local = []
        for w in W:
            v = sum(x*y for x,y in zip(w,z))
            if v not in index:
                index[v] = len(X)
                X.append(v)
            hits[v] = hits.get(v,0)+1
            local.append(index[v])
        edges.update(expected(E,local))
    assert len(X)==6*len(a)-9 and len(edges)==6*len(E)
    assert {u for u in hits if hits[u]>1}=={Q*base**i for i in range(9)}
    assert max(hits.values())==2
    assert triples(X)==edges
    return X,edges


def layouts():
    P=list(permutations(range(3)))
    pairs=list(combinations(range(3),2))
    def good(A,B):
        for (i,l),(j,k) in product(pairs,repeat=2):
            D={(A[i][j],A[i][k]),(A[l][k],A[l][j]),
               (B[j][i],B[j][l]),(B[k][l],B[k][i])}
            if not any({(a,b),(b,c),(a,c)}<=D for a,b,c in P):
                return False
        return True
    A=[[ (i+j)%3 for j in range(3)] for i in range(3)]
    B=[[ (i+j+1)%3 for i in range(3)] for j in range(3)]
    assert good(A,B)
    count=sum(good((P[0],)+M[:2],M[2:]) for M in product(P,repeat=5))
    print("K33 sufficient test:",count,"of",6**5)
    assert count>0
    # K4. At each vertex point towards the root incident with both midpoints.
    V=set(range(4))
    for f in product(*(sorted(V-{v}) for v in range(4))):
        assert any(all(f[x] in (C[i-1],C[(i+1)%k]) for i,x in enumerate(C))
                   for k in (3,4) for C in permutations(range(4),k))
    print("K4 obstructions: 81 of 81")
    for a in ([0,1,2,5,10],[0,9,11,13,18,25],[0,9,11,13,18,25,1000],
              [143,0,226,166,124,162,62,106,114,98,134,1000]):
        R,_,_,E=weights(a)
        for C in combinations(R,3):
            X,H=lift(a,C)
            print("lift",len(a),len(E),C,"->",len(X),len(H))


def potential():
    # coefficient triples with the low-potential K22 and 5-vertex thresholds
    for A,B,C,L,K,nO,nE in [(1,1,4,0,0,16,17),
                             (4,3,15,2,3,34,35),
                             (13,9,48,8,12,52,53)]:
        two=2*A
        three=A+2*B
        assert C-A-B>=two and A+2*B>=two
        assert A+two>=three and 2*A+B>=three and three-1-A-B<=L
        assert L<=K<A and C-A-4*B<=0 and C-A-2*B>K
        assert L+C-A-2*B<two and K+C-A-2*B<three
        assert L+C-2*A-2*B<=K
        for cases,low,first in [((0,1),L+1,nO),((2,3,4,5),three,nE)]:
            ok=[]
            for n in range(3,101):
                for d in range(3,n+1):
                    for D in cases:
                        if (4*n-D)%9:continue
                        t=(4*n-D)//9
                        p=A*n+B*(n-d)-C*t
                        if p>=low:ok.append((n,d,D,t,p))
            assert ok[0][0]==first
            print("potential",A,B,C,cases,"first parameter",ok[0])


# Original vertices reordered: inputs 0,1, outputs 2,3, private vertices 4,...,10.
BLOCKS=(
    (143,0,226,166,124,162,62,106,114,98,134),
    (119,0,208,178,76,162,152,148,116,156,134),
    (228,107,0,48,124,136,112,96,68,176,90),
    (242,81,114,60,94,136,52,104,168,68,0),
    (194,75,0,72,94,112,76,80,144,56,66),
    (230,77,54,0,74,108,40,64,152,80,96),
    (0,192,65,89,42,41,43,61,21,117,80),
    (240,95,0,36,88,104,72,44,164,100,102),
    (19,282,58,64,38,24,52,48,0,104,160),
    (51,190,30,0,74,56,92,52,28,60,132),
    (0,200,97,88,106,125,87,53,153,89,121),
    (0,172,59,80,38,37,39,19,105,55,71),
    (246,107,54,0,106,128,80,176,108,88,84),
    (258,95,48,0,94,140,104,176,96,52,114),
    (0,192,97,73,90,83,101,45,141,121,112),
)
# Six columns in ordered output-color order 01,02,10,12,20,21 with input colors 01.
# Two hex digits per outcome, low bit for vertex 4, high bit for vertex 10.
CERT="""
6054514c3232290f0f 50296451621e0f2916 5064612952320d1e0f 50641e0f6251162929 604c6129321e0f5116 60541e0f623229510d
60454545321a1a392e 606149451a392e1616 60541607494932392e 6054392e4949321607 1861161662392e4945 1845392e62321a4545
12614c4c433432390f 0c52614c343a0f4331 0c525252612c25390f 0c525c0f61322c4331 124c5219342e0f6161 124c4e0f4934326131
42622c2c51491a3517 0662342c513a174949 42492a2a5454293517 062a3a354954544329 0a624943543c173429 0a623c175449433429
42492c2c5252293517 0c62492c523c174331 42626229491c1c3517 0c623a175454294329 4251622c543a390d07 422c3c175452432929
4262343449491c330f 0c626234511e0f4931 4249492c543432330f 0c2c630f5254324931 0c62494954330f3432 0c622e0f5451493231
422a2929545454330f 0c626229541e0f5131 42512c0d231c0d7272 0c2c722e5249315107 0c62510d1c7272230d 0c622e0f5452513129
2262545449291a2d17 22625454491e172929 224a4a315454292d17 224c2d175432324949 0a624a31542d175429 0a622d173249295454
0c62625251311c2d0f 225462621c2d0f5119 22514c4c5232312d0f 224c2d0f5452325129 0c62514c322d0f5231 0c622d0f5431295252
0c625252611c0d3927 064c62521c39276119 24614c1952521c2b27 064c392752521c6129 0c52614c342b275219 0c623927611c0d5252
246161344a4a1a1d17 245261614a2b171c1c 4252341c614c292b17 24522b1761614c1c1a 426143342a631d1c1c 42613517614a2a1c1c
426132314c4c2a1d17 225234344c2b174949 42493416612a1c6917 221669174a61611c1c 065249342a6917611c 06323917614c4a611c
425858232525235c1e 22585825435c1e2523 42545423682a231d1d 22541e1d6858234325 06585423685c1d2323 0658361d6843255823
245454294a4a23331d 245854294a331e4325 42525225682c231d1d 24521e1d5868234325 42585225681e1d2523 4225721d6843231c1c
6058581661190e2727 067058580e27276119 601916076858582727 0652272768584c3119 065861526827271c19 06582727686113581c
""".strip().splitlines()
MASKS=({0,1,2,3},{0,4,5,6},{1,4,7,8})


def palette():
    pairs=list(permutations(range(3),2))
    assert len(BLOCKS)==len(CERT)==15
    count=0
    for X,row in zip(BLOCKS,CERT):
        E=triples(X)
        assert len(E)==9 and len(row.split())==6
        for ab,cd in product(pairs,repeat=2):
            # Relabel the colors of the certificate. The permutation of the nine
            # outcomes is obtained by matching their sets of incident colors.
            pi=(*ab,3-sum(ab))
            out=tuple(pi.index(t) for t in cd)
            data=bytes.fromhex(row.split()[pairs.index(out)])
            assert len(data)==9 and max(data)<128
            perm=[]
            for d in range(9):
                t=next(t for t in range(9) if t not in perm and
                       all((d in MASKS[i])==(t in MASKS[pi[i]]) for i in range(3)))
                perm.append(t)
            W=[MASKS[i] for i in ab+cd]+[
                {perm[j] for j,r in enumerate(data) if r>>i&1} for i in range(7)]
            assert all(len(w)==4 for w in W)
            assert all(W[a]|W[b]|W[c]==set(range(9)) for a,b,c in E)
            count+=1
    print("three-color port assignments:",count,"outcomes:",9*count)


def core51():
    # Recover 4^5 mixed chains and all 45 choices for the middle anchor.
    # Only the 4 added points change with the choice of anchor.
    T=(BLOCKS[0],(0,143,166,226,82,164,204,196,182,168,132),
       BLOCKS[1],(0,119,178,208,76,152,162,148,126,176,144))
    def edges(E):return {tuple(sorted(e)) for e in E}
    H=[edges(triples(x)) for x in BLOCKS]
    for i,X in enumerate(BLOCKS):
        E=H[i]
        masks=[sum(1<<x for x in e) for e in E]
        seen=set()
        tight_all=set()
        tight_small=set()
        for S in range(2048):
            if all(S&m for m in masks):
                assert S.bit_count()>=4+int(bool(S&3))+int((S&12)==12)
                if (S&3)==3 and S.bit_count()==5+int((S&12)==12):
                    tight_all.update(x for x in range(2,11) if S>>x&1)
                    if S.bit_count()==5:tight_small.update(x for x in range(2,11) if S>>x&1)
                if S.bit_count()==4:seen.update(x for x in range(11) if (S>>x)&1)
        assert seen==set(range(2,11))
        if i<2:assert tight_all==tight_small=={2,3,7,8,9,10}
    for j,t in enumerate(T):assert edges(triples(t))==H[j//2]
    count=0
    tight=0
    for word in product(range(4),repeat=5):
        A=[0,1]
        ends=[0,1]
        wanted=set()
        for j in word:
            x,y=[A[i] for i in ends]
            z=T[j]
            M=max(z[:2])
            ids=(ends if z[0]==0 else ends[::-1])+list(range(len(A),len(A)+9))
            A=[v*M for v in A]+[x*M+(y-x)*t for t in z[2:]]
            wanted.update(tuple(sorted(ids[i] for i in e)) for e in H[j//2])
            ends=[ids[3-j%2],ids[2+j%2]]
        A=[8*v for v in A]
        E=triples(A)
        assert len(A)==47 and len(E)==45 and edges(E)==wanted
        pairs={A[i]+A[j]:(i,j) for i,j in combinations(range(47),2)}
        idx={2*v:i for i,v in enumerate(A)}
        R=16*(1+max(map(abs,A)))
        for b in range(2,47):
            anchors=[0,b,1]
            X=A+[R]
            for i in anchors:
                assert (X[-1]+A[i])%2==0
                X.append((X[-1]+A[i])//2)
            both=idx.copy()
            both.update((2*X[i],i) for i in range(47,51))
            assert len(both)==51
            assert all(2*X[i] not in pairs for i in range(47,51))
            seen=set()
            added=set()
            for j in range(47,51):
                for i in range(j):
                    v=X[i]+X[j]
                    assert v not in pairs and v not in seen
                    seen.add(v)
                    if v in both:added.add((both[v],i,j))
            assert added=={(48+i,t,47+i) for i,t in enumerate(anchors)}
            if b==2:assert triples(X)==E|added
            count+=1
            tight+=int(b in (4,5,6))
    assert (count,tight)==(46080,3072)
    print("51-point integer inputs (parameter count)",count,"tau=22",tight,"tau=21",count-tight)


if __name__=="__main__":
    layouts()
    potential()
    palette()
    core51()
    print("CHECKS PASSED")
