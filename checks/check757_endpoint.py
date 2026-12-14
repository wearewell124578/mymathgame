"""Checks for Erdos757_endpoint.md. Standard Python 3.10+, no -O."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

if not __debug__:
    raise RuntimeError("Please enable assertions")


def check_prices():
    def A(r, b, j):
        return 64 * (1-j) * F(2, 8)**(r-b) * F(3, 8)**b

    def T(r, b, j, n, end):
        return (36 - 16*(r-2*n) + 18*(end-2*j)
                + 8*b - 16*n*(r == 2) + 160*n*(r == 0))

    singles, pairs = [], []
    roles = [(0, 0), (1, 0), (0, 1)]
    for j, n in roles:
        for r in range(3 if j+n else 5):
            for b in range(r+1):
                singles.append(5*A(r,b,j) - T(r,b,j,n,0))
    for (j, n), (k, m), x, y in product(roles, roles, range(2), range(2)):
        if j and k:
            continue
        a, b = A(1,x,j), A(1,y,k)
        pairs.append(5*(a+b-a*b/64) - T(1,x,j,n,1) - T(1,y,k,m,1))
    assert min(singles) == min(pairs) == 0
    assert F(1,2)+F(36,5*128) == F(89,160) == F(5,9)+F(1,1440)
    assert F(1,2)+F(8,128) == F(9,16) == F(5,9)+F(1,144)
    for x, y in product((2, 3), repeat=2):
        assert x*y >= 3 + 3*(x-2) + 3*(y-2)
        assert 8*(x+y) - x*y - 3*(x+y-4) >= 28
        assert 8*min(x,y) - 3*(x+y-4) >= 13
        assert 8*x-3*(x-2) >= 16 and -3*(x-2) >= -3
    print('price cases:', len(singles), len(pairs), 'minimum slacks:', min(singles), min(pairs))


def check_component_table():
    count = 0
    for l in range(2, 11):
        for path in (0, 1):
            if not path and l < 5:
                continue
            odd = (1-path)*(l%2)
            for numbers in product((2, 3), repeat=l-path-odd):
                b = sum(a==3 for a in numbers)
                if path or odd:
                    candidates = ([8*numbers[0]]
                                  + [a*c for a,c in zip(numbers,numbers[1:])]
                                  + [8*numbers[-1]])
                else:
                    candidates = [a*c for a,c in zip(numbers,numbers[1:]+numbers[:1])]
                for incoming in range(-1, l):
                    z = list(candidates)
                    if incoming >= 0:
                        z[incoming] = 0
                    j = int(incoming >= 0)
                    i = j * (not ((odd or path) and incoming in (0, l-1)))
                    s = l-2*(odd or path)
                    lhs = sum(z) - odd*F(z[0]*z[-1],64)
                    rhs = 8*l+6*(b-s+i)+14*(odd-j)+6*path
                    assert lhs >= rhs
                    count += 1
    for j,t in [(1,0),(0,1),(0,0)]:
        assert 64*(1-j) >= 14-14*j+32*t
    print('component cases (length 2..10):', count)


def phase_check(vertices, rows, exceptions):
    """Rows are (u,v,c) where c labels the edge uv. Exceptions use row numbers."""
    C, V, B = set(c for u,v,c in rows), set(vertices), set(exceptions)
    assert len(C)==len(rows)
    assert len({frozenset((u,v)) for u,v,c in rows})==len(rows)
    adjacency, normal = defaultdict(list), defaultdict(list)
    blocked, paired, degree = set(), set(), Counter()

    def equation(u,v,s):
        adjacency[u].append((v,s))
        adjacency[v].append((u,s))

    for i,(u,v,c) in enumerate(rows):
        assert len({u,v,c})==3 and {u,v,c} <= V
        degree.update((u,v))
        if i in B:
            assert u not in paired and v not in paired
            paired.update((u,v))
            blocked.add(c)
            equation(u,v,1)
            equation(u,c,-1)
        else:
            normal[u].append(c)
            normal[v].append(c)
            equation(u,v,-1)
    assert all(degree[x]==2 for x in paired)
    assert all(degree[x]<=2 for x in C)
    assert all(not (rows[i][0] in blocked and rows[i][1] in blocked) for i in B)
    sign, root = {}, {}
    for start in V:
        if start in root:
            continue
        sign[start]=1
        root[start]=start
        stack=[start]
        while stack:
            u=stack.pop()
            for v,s in adjacency[u]:
                if v in sign:
                    assert sign[v]==sign[u]*s
                else:
                    sign[v]=sign[u]*s
                    root[v]=start
                    stack.append(v)

    def table(x):
        if x in blocked:
            return []
        return ([(root[x],root[y]) for y in normal[x]]
                + [(root[y],root[z]) for y in normal[x] for z in normal[y]])

    def forest(edges):
        parent={}
        def find(x):
            while x in parent:
                x=parent[x]
            return x
        for u,v in edges:
            a,b=find(u),find(v)
            assert a!=b
            parent[a]=b

    for x in V:
        forest(table(x))
    for i in B:
        x,y,_=rows[i]
        forest(table(x)+table(y))

    gain={x: F(x not in blocked) *
          prod((1-F(1,2)**len(normal[y]))/2 for y in normal[x]) for x in V}
    for i in B:
        x,y,_=rows[i]
        assert len(normal[x])==len(normal[y])==1
    net=sum(gain.values())-sum(gain[rows[i][0]]*gain[rows[i][1]] for i in B)
    assert net >= F(36,5*64)*len(V)
    return (len(V)+net)/2, len(set(root.values()))


def family(k):
    labels = list(product(range(5),repeat=3))
    base = 2**(k+1)+1
    x = {(0,a):2**k * base**(a[0]+5*a[1]+25*a[2]) for a in labels}
    rows, exceptions = [], set()
    for i in range(k):
        j=i%3
        for a in labels:
            b=list(a)
            b[j]=(b[j]+1)%5
            u,v,y=(i,a),(i,tuple(b)),(i+1,a)
            x[y],rem=divmod(x[u]+x[v],2)
            assert not rem
            if a[j]==a[(j+1)%3]:
                exceptions.add(len(rows))
            rows.append((u,v,y))
    return x,rows,exceptions


def verify_family(k):
    x,rows,exceptions=family(k)
    n=len(x)
    assert len(set(x.values()))==n==125*(k+1) and len(rows)==125*k
    assert len(exceptions)==25*k
    labels=list(x)
    values=[x[a] for a in labels]
    centers={2*v:a for a,v in x.items()}
    sums,aps=set(),set()
    for a,b in combinations(range(n),2):
        total=values[a]+values[b]
        assert total not in sums
        sums.add(total)
        if total in centers:
            aps.add((frozenset((labels[a],labels[b])),centers[total]))
    assert aps=={(frozenset((u,v)),c) for u,v,c in rows}
    pairs=Counter(frozenset(p) for e in rows for p in combinations(e,2))
    assert max(pairs.values())==1
    adj=defaultdict(set)
    special,marked=set(),set()
    for t,(u,v,w) in enumerate(rows):
        adj[u].add(v)
        adj[v].add(u)
        if t in exceptions:
            special.add(frozenset((u,v)))
            marked.add(w)
    unseen=set(x)
    counts=Counter()
    while unseen:
        a=unseen.pop()
        stack,comp=[a],{a}
        while stack:
            u=stack.pop()
            for v in adj[u]:
                if v not in comp:
                    comp.add(v)
                    unseen.remove(v)
                    stack.append(v)
        counts[len(comp)]+=1
        assert len(comp & marked)<=1
        if len(comp)>1:
            assert len(comp)==5 and all(len(adj[v])==2 for v in comp)
            assert sum(frozenset(pair) in special for pair in combinations(comp,2))==1
    assert counts=={5:25*k,1:125}
    lower,roots=phase_check(x,rows,exceptions)
    assert lower>=F(9*n,16) and roots==125
    print('layers, n, m, disjoint C5, phases, bound:',k+1,n,len(rows),25*k,roots,lower)



def five_laws(active):
    from itertools import permutations
    def partitions(vertices):
        if not vertices:
            yield ()
            return
        a = vertices[0]
        for blocks in partitions(vertices[1:]):
            yield ((a,),)+blocks
            for i,block in enumerate(blocks):
                yield blocks[:i]+((a,)+block,)+blocks[i+1:]

    out=set()
    for blocks in partitions(tuple(range(5))):
        group_laws=[]
        for block in blocks:
            options=set()
            if not active:
                options.add((0,)*(5-len(block))+tuple(1<<u for u in block))
            else:
                for image in permutations(range(5),len(block)):
                    masks=[]
                    for j in range(5):
                        masks.append(sum(1<<u for u,v in zip(block,image)
                                         if (v-j)%5 in (0,1,3)))
                    options.add(tuple(sorted(masks)))
            group_laws.append(options)
        for laws in product(*group_laws):
            counts=Counter(sum(masks) for masks in product(*laws))
            out.add(tuple(counts[i]*5**(5-len(blocks)) for i in range(32)))
    assert all(sum(law)==5**5 for law in out)
    return out


def check_five():
    H=[[max(s.bit_count() for s in range(32)
            if not (s&z) and not (a&s&((s>>1)|(s<<4))))
        for a in range(32)] for z in range(32)]
    def dot(v,w):
        return sum(x*y for x,y in zip(v,w))
    lower,upper=five_laws(False),five_laws(True)
    assert (len(lower),len(upper))==(52,333)
    best=5**11
    for v in lower:
        h=[dot(v,row) for row in zip(*H)]
        best=min(best,min(dot(h,w) for w in upper))
    assert F(best,5**10)==F(1612,625)
    # A witness attaining the minimum with the five labels in cyclic order.
    flags=[(0,0,0,1,4),(0,0,0,2,8),(0,0,0,0,16)]
    assert sum(H[sum(z)][a] for z in product(*flags)
               for a in (11,22,13,26,21)) == 1612
    assert (3+F(best,5**10))/10 == F(3487,6250) > F(5,9)
    totals=[sum(H[0][a] for a in range(32) if a.bit_count()==k) for k in range(6)]
    assert totals==[5,20,35,30,15,2]
    value=sum(number*F(2,5)**k*F(3,5)**(5-k) for k,number in enumerate(totals))
    assert value == F(11179,3125)
    assert (2+value)/10 == F(17429,31250) > F(5,9)
    print('five-cycle cases:', len(lower), len(upper), F(best,5**10), value)

    A,B,C,D = [[8*17**(5*j+i) for i in range(5)] for j in range(4)]
    x=[(a+b)//2 for a,b in zip(A,B)]
    y=[(x[i]+x[(i+1)%5])//2 for i in range(5)]
    rings=[tuple(x)]+list(zip(A,B,y,C,D))
    rows={(min(u,v),max(u,v),(u+v)//2)
          for ring in rings for u,v in zip(ring,ring[1:]+ring[:1])}
    vertices=sorted(set().union(*rows))
    assert len(vertices)==50 and len(rows)==30
    assert len({u+v for u,v in combinations(vertices,2)})==1225
    assert {(u,v,(u+v)//2) for u,v in combinations(vertices,2)
            if (u+v)%2==0 and (u+v)//2 in vertices}==rows
    assert len({frozenset(pair) for row in rows for pair in combinations(row,2)})==90
    total=0
    for choices in product(range(5),repeat=5):
        z=sum(1<<i for i,j in enumerate(choices) if j==0)
        a=sum(1<<i for i,j in enumerate(choices) if (2-j)%5 in (0,1,3))
        assert not (z&a)
        total+=H[z][a]
    assert total==7691 and F(total,5**5)<F(23,9)
    print('50-point example:',len(vertices),len(rows),F(total,5**5))



def verify_odd_layers():
    from random import Random
    rng=Random(757)
    samples=[(5,[(5,)]*20),(15,[(5,5,5),(15,)]*5),
             (20,[(7,13),(9,11),(5,15),(5,5,5,5)]*2)]
    for N,layers in samples:
        k=len(layers)
        base=2**(k+1)+1
        current=[2**k*base**j for j in range(N)]
        all_points=set(current)
        triples=set()
        for sizes in layers:
            assert sum(sizes)==N
            if N>5:
                rng.shuffle(current)
            after=[]
            start=0
            for length in sizes:
                circle=current[start:start+length]
                for a,b in zip(circle,circle[1:]+circle[:1]):
                    assert (a+b)%2==0
                    y=(a+b)//2
                    after.append(y)
                    triples.add((min(a,b),y,max(a,b)))
                start+=length
            all_points.update(after)
            current=after
        n=N*(k+1)
        assert len(all_points)==n and len(triples)==N*k
        assert len({x+y for x,y in combinations(all_points,2)})==n*(n-1)//2
        aps={(x,(x+y)//2,y) for x,y in combinations(sorted(all_points),2)
             if (x+y)%2==0 and (x+y)//2 in all_points}
        assert aps==triples
        print('odd layers: width, rounds, n, m:',N,k,n,len(aps))



def verify_forests():
    from random import Random
    rng=Random(1357)
    k=12
    base=2**(k+1)+1
    def basis(j):
        return 2**k*base**j
    current=[basis(i) for i in range(20)]
    next_index=20
    values=set(current)
    designated=set()
    for i in range(k):
        rng.shuffle(current)
        # A 5-cycle with five attached leaves, a tree and an isolated vertex.
        edges=[(j,(j+1)%5) for j in range(5)]+[(0,j) for j in range(5,10)]
        edges.extend((j,j+1) for j in range(10,len(current)-2))
        after=[]
        for u,v in edges:
            a,b=sorted((current[u],current[v]))
            assert (a+b)%2==0
            y=(a+b)//2
            assert y not in values
            values.add(y)
            designated.add((a,y,b))
            after.append(y)
        for _ in range(1+2*(i%2)):
            new=basis(next_index)
            next_index+=1
            assert new not in values
            after.append(new)
            values.add(new)
        current=after
    n=len(values)
    assert len({x+y for x,y in combinations(values,2)})==n*(n-1)//2
    assert {(x,(x+y)//2,y) for x,y in combinations(sorted(values),2)
            if (x+y)%2==0 and (x+y)//2 in values}==designated
    print('forest layers: rounds, n, m:',k,n,len(designated))


if __name__=='__main__':
    check_prices()
    check_component_table()
    for k in (1,2,3,4,7,12):
        verify_family(k)
    check_five()
    verify_odd_layers()
    verify_forests()
