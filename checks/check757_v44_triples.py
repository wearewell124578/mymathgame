"""Draft 44 sections 4.3.1-2 and 4.5. Use alongside check757_v43_middle
and the older obstruction and attachment verifiers."""
from itertools import combinations_with_replacement, permutations, product
from collections import Counter
assert __debug__
a,b,c,t,r = 189,147,54,738,5
from check757_v42_incompat import exact,marks,deg
v=54
assert v-b+c+r<0 and v-b+2*c+r==20<12+2*r
assert v-b+2*c-3*r==0
assert v+a+c+r==302 and v+2*a+c==486
assert 486-21<467 and 486+5-30<467
assert 496<2*a+b-r and 496-2*(a+b)+3*c+2*r<0
assert 486-(t-a-b-r)==89
assert 73-b+2*c+r==39 and 68-b+2*c<21+10
assert v+3*a+b+c-t==84<64+21
assert v-2*a-3*b+t==-27 and -27+5*r<0
assert -27+5*r+c==52 and -27+4*r+c<51
assert -27+3*r+c==42
assert v-3*a-3*b+2*t+3*r==537
assert 537-2*a-b+r<21 and 537-a-2*b+r==59<64
assert v-3*a-2*b+t+6*r<0 and v-4*a-5*b+2*t+4*r==59
assert 201-b+2*c+r==167 and 201-b==54
assert v-4*a-4*b+2*t+2*r==196<201
assert 9*a+6*b+c-3*t-9*r>54
assert 64-3*a-3*b+2*t+r==537
assert 537-8*a-10*b+4*t+5*r==532
assert 532-520<21 and 532<t-b-3*r
assert 32+(-5*a-8*b+2*c+3*t+3*r)==248
assert 248-201==47<21+30 and 248-189-21==38<42
print("Integer inequalities passed")
edges=cases=0
for E in exact():
    if len(E)!=7:continue
    for e in E:
        edges+=1
        if marks([f for f in E if f!=e]):
            cases+=1
            assert min(deg(E)[z] for z in e)>=2
assert (edges,cases)==(28,4)
# Four crossing tasks. 0 is a possible leaf, 1 and 2 its neighbors.
from itertools import combinations
pos=range(4)
labels=[p for p in product(range(5),repeat=4) if len(set(p))>=3]
def choose(x,i,j):
    return set((x[i],x[j])) not in ({0,1},{0,2})
def choices(x):
    return {frozenset((i,j)) for i,j in combinations(pos,2) if choose(x,i,j)}
left={frozenset(choices(x)) for x in labels}
right={frozenset(choices(x)) for x in labels if not set(x)<={0,1,2}}
for A,B in product(left,right):
    assert any(frozenset(pos)-P in B for P in A)
print('Ten-point blocks, deletions and cross-task patterns PASS',edges,cases,len(left),len(right))
parts=set("BCD")
for Q,S in product(permutations(sorted(parts),2), repeat=2):
    if set(Q+S)!=parts: continue
    for omit in parts:
        assert any(omit!=q and omit!=s and q!=s for q,s in product(Q,S))
counts=Counter()
# A position denoted B,C,D stands for an endpoint in the respective block.
# p,q,r lie on a single edge, z is already of degree three in J.
pairs=[p for p in combinations_with_replacement("BCDpqr",2) if set(p)&parts]
for E in product(pairs,repeat=3):
    occ=lambda x:sum(e.count(x) for e in E)
    if occ("p")!=1 or max(occ("q"),occ("r"))>1: continue
    if any(sum(i in e for e in E)<2 for i in "BC"): continue
    if occ("D"):
        assert any(all(i in e for i,e in zip(P,E)) for P in permutations(sorted(parts)))
        counts['match']+=1
        continue
    if occ("q")+occ("r")<1:continue
    assert occ("q")+occ("r")==1 and ('B','C') in E
    t0='q' if occ("q") else 'r'
    B=next(e[0] for e in E if 'p' in e)
    C=next(e[0] for e in E if t0 in e)
    assert {B,C}=={'B','C'}
    counts['special']+=1
    def cover(rows):
        return all(set(e)&set(rows) for e in ('pqr','qza','rbc','zuv','zst','xp1','x'+t0+'2','x34'))
    # B positions 1,3,s. C positions 2,4,t. D positions u,v on Q.
    assert cover('13'+'2'+'zr') and cover('24'+'1'+'zr')
    assert cover('s1'+'4'+'u'+'qr')
assert counts['special']==24 and counts['match']>0
print("Three component assignments:",dict(counts))

# One of three surviving slots y, s_B, s_C in each component;
# b is an isolated point. Use '?' to distinguish that point in x's pairs.
isolated=Counter()
for E in product(combinations_with_replacement("BCDpqr?",2),repeat=3):
    occ=lambda x:sum(e.count(x) for e in E)
    if occ("p")!=1 or max(occ("q"),occ("r"),occ("?"))>1:continue
    if any(len(set(e)&set("pqr"))>1 or set(e)=={"?","r"} for e in E):continue
    if any(sum(i in e for e in E)<2 for i in "BC"):continue
    if occ("D"):
        assert any(all(i in e for i,e in zip(P,E)) for P in permutations(sorted(parts)))
        isolated['match']+=1
        continue
    if occ("q")+occ("r")+occ("?")<1:continue
    if any(set(e)=={'p','?'} for e in E):
        assert E.count(('B','C'))==2
        assert all(set(e)&set('qb') for e in ['pqr','qza','rbc','zyb','xpb'])
        isolated['joint']+=1
    else:
        assert ('B','C') in E and all(set(e)&parts for e in E)
        isolated['split']+=1
assert all(isolated[k] for k in ['match','joint','split'])
print("Assignments with an isolated vertex:",dict(isolated))
