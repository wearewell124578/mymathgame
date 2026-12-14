"""Independent verifier, Erdos #757 draft 15. Python 3.10+; keep assertions.
No terminal compatibility pruning, no four-cover test, no subtree code.
The vertices are relabeled to 0..13. The last three are center,x,y.
"""
from itertools import combinations
from functools import cache
from hashlib import sha256

def triple(*args):
    return sum(1<<u for u in args)

def bits(n):
    while n:
        i=n&-n
        yield i.bit_length()-1
        n-=i

def forbidden(E):
    # Pick the two transverse triples first. Their complementary
    # three joining edges must run through a common vertex.
    for a,b in combinations(E,2):
        if a&b:continue
        count=[0]*14
        for e in E:
            if not (e&a and e&b):continue
            rest=e&~(a|b)
            if rest: count[rest.bit_length()-1]+=1
        if max(count)==3:return True
    return False

def recheck(E):
    touch=[sum(1<<i for i,e in enumerate(E) if e>>v&1) for v in range(14)]
    assert max(m.bit_count() for m in touch)<=3
    assert all((a&b).bit_count()<=1 for a,b in combinations(E,2))
    @cache
    def optimum(mask):
        if not mask:return 0
        edge=E[mask.bit_length()-1]
        return 1+min(optimum(mask&~touch[x]) for x in bits(edge))
    all_edges=(1<<len(E))-1
    assert optimum(all_edges)==6
    for u,v in combinations(range(14),2):
        assert optimum(all_edges&~touch[u]&~touch[v])==4

def run(description):
    orig=[tuple(map(int,tr)) for tr in description.split()]+[(10,11,12)]
    labels=sorted(set().union(*orig))
    assert len(labels)==11
    base=[triple(*(labels.index(v) for v in e)) for e in orig]
    eligible=[j for j in range(11) if sum(e>>j&1 for e in base)<3]
    usedtwice=triple(*(j for j in eligible if sum(e>>j&1 for e in base)==2))
    # Exhaustive set of potential size-five covers, even allowing
    # the center or either added leaf among their five points.
    five=[]
    for seq in combinations(range(14),5):
        m=triple(*seq)
        if all(m&e for e in base):five.append(m)
    @cache
    def hits(edge):
        return sum(1<<j for j,c in enumerate(five) if c&edge)
    variants=[]
    for S in combinations(eligible,5):
        if max(S)<8:continue
        for t in S:
            a,*others=[x for x in S if x!=t]
            for b in others:
                p=triple(a,b)
                q=triple(*(x for x in others if x!=b))
                if any(e&p==p or e&q==q for e in base):continue
                def make(leaf):
                    edges=(triple(leaf,11,t),p|(1<<leaf),q|(1<<leaf))
                    return edges,hits(edges[0])&hits(edges[1])&hits(edges[2])
                # Canonicalize only for comparing final certificates.
                name=(labels[t],)+tuple(sorted(tuple(labels[i] for i in bits(pair)) for pair in (p,q)))
                variants.append((t,p,q,triple(*S)&usedtwice,make(12),make(13),name))
    passed=[]
    legal=0
    for left,right in combinations(variants,2):
        t,p,q,m,(e,x),_,g=left
        u,r,s,n,_,(f,y),h=right
        if t==u or m&n or p==r or p==s or q==r or q==s:continue
        legal+=1
        if x&y:continue
        full=base+list(e+f)
        if forbidden(full):continue
        recheck(full)
        passed.append(tuple(sorted((g,h))))
    digest=sha256(repr(sorted(passed)).encode('ascii')).hexdigest()
    return len(variants),legal,len(passed),digest

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    reference={'U1':'44eaaf122af23380e55c630b354d134c695147fa47f09d4cc62b275095a13003',
               'L6':'adae0f8e47acffddfc2f517faaaedc04cf1bb177475e3d3ea8305ffaeafaba48',
               'L7':'5e212f00a7d88423c57d368146ee65c0238e5ee3613986feb523ef2ff8ac740b'}
    # The five remaining edges are listed explicitly.
    for name,desc in [('U1','025 067 689 784 795'),
                      ('L6','012 345 914 925 907'),
                      ('L7','012 345 036 914 925')]:
        n,m,k,digest=run(desc)
        print(name,n,m,k,digest)
        assert digest==reference[name]
        assert (n,m,k)==((2955,731766,24) if name=="L7" else (1941,366528,36))
    print('crosscheck PASS')
