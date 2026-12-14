"""Finite (4,5) sets for Erdos #757. Python 3.10+, run without -O.
The base and affine map are from anonymous submission 7bkzb8:
https://www.erdosproblemaday.com/submission/7bkzb8
The four restrictions below are checked directly, using only integers.
"""
from itertools import combinations, combinations_with_replacement
from functools import cache

BASE=(0,49,75,83,98,101,117,119,121,159,269)
O=tuple(range(11))
CASES={
    16:(10,[O[:-1],(0,1,2,3,5,6,9,10)]),
    29:(17,[O]*3),
    42:(24,[O[1:9]]+[O]*3+[(0,1,2,3,4,6,8,9,10)]),
    55:(31,[O[:-1]]+[O]*5),
}

def copies(spec):
    scale=269**(len(spec)-1)
    values=[x*scale for x in BASE]
    out=[]
    for j,indices in enumerate(spec):
        if j:
            assert all(x%269==0 for x in values)
            values=[101*scale+18*(x//269) for x in values]
        out.append(tuple(values[i] for i in indices))
    return out

def sidon(S):
    return len({a+b for a,b in combinations_with_replacement(S,2)})==len(S)*(len(S)+1)//2

def dynamic(blocks):
    # Upper bound using only the within-block Sidon property.
    # A feasible optimum is also reconstructed, then checked globally.
    best={frozenset():()}
    seen=set()
    for j,block in enumerate(blocks):
        incoming=seen.intersection(block)
        later=set().union(*blocks[j+1:])
        assert not (seen-set(block))&later
        outgoing=set(block)&later
        nxt={}
        for s in range(len(block)+1):
            for group in combinations(block,s):
                state=frozenset(incoming.intersection(group))
                if state not in best or not sidon(group):continue
                key=frozenset(outgoing.intersection(group))
                witness=best[state]+tuple(x for x in group if x not in incoming)
                if key not in nxt or len(nxt[key])<len(witness):nxt[key]=witness
        best=nxt
        seen.update(block)
    return best[frozenset()]

def exact_tau(V):
    # Independent exact hitting-set recursion on every progression,
    # including any crossing different blocks. No precomputed templates.
    idx={x:i for i,x in enumerate(V)}
    edges=[(idx[a],idx[(a+c)//2],idx[c]) for a,c in combinations(V,2)
           if (a+c)%2==0 and (a+c)//2 in idx]
    hit=[sum(1<<i for i,e in enumerate(edges) if j in e) for j in range(len(V))]
    @cache
    def solve(mask):
        if not mask:return 0
        e=edges[(mask&-mask).bit_length()-1]
        return 1+min(solve(mask&~hit[v]) for v in e)
    return solve((1<<len(edges))-1),len(edges)

def verify(verbose=False):
    if not __debug__:raise RuntimeError('Run without -O')
    # Sharpness of the additive term. Ma and Tang, arXiv:2602.23282, Lemma 5.1.
    M=(0,136,200,243,246,249,272,286,298,323,400,528,596,1056)
    assert all(len({b-a,c-a,d-a,c-b,d-b,d-c})>=5 for a,b,c,d in combinations(M,4))
    assert len(dynamic([M]))==len(M)-exact_tau(M)[0]==8
    assert 13*8-7*len(M)==6
    print("Ma-Tang n 14 h 8 additive term 6")
    for n,(target,spec) in CASES.items():
        T=copies(spec)
        V=sorted(set().union(*T))
        assert len(V)==n
        total=0
        for a,b,c,d in combinations(V,4):
            assert len({b-a,c-a,d-a,c-b,d-b,d-c})>=5
            total+=1
        W=dynamic(T)
        tau,m=exact_tau(V)
        assert set(W)<=set(V) and len(set(W))==len(W) and sidon(W)
        assert len(W)==n-tau==target==(7*n+18)//13
        print('n',n,'quadruples',total,'progressions',m,'tau',tau,'h',len(W))
        if verbose:
            print('A =',V)
            print('Sidon =',sorted(W))
    print('finite witnesses PASS')

if __name__=='__main__':
    import sys
    verify('--show' in sys.argv)
