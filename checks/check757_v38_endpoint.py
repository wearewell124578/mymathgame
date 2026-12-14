"""Exact checks and the endpoint sampling algorithm. Python 3.10+, no -O."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, prod

if not __debug__:
    raise RuntimeError("Enable assertions.")


def verify_numbers():
    assert (F(1,2)+(1-F(2,5))*(F(2,5)**2+F(2,5)**4)/2
            == F(3473,6250) == F(5,9)+F(7,56250))
    assert F(6,125)*56250==2700 and F(24,3125)*56250==432
    assert F(1,2)+F(5,11)**2*F(6,11)/2 == F(1,2)+F(75,1331) > F(5,9)
    for d in range(4):
        assert F(1,2)**d >= F(4-d,8)
    # Local inequality in section 3, both with and without a conflicting pair.
    for d in range(12):
        for r in range(d+1):
            for bad in (0,1):
                if bad and (d<2 or not r or r>d-1):
                    continue
                contribution = F(1,2)+F(1-bad,4)*F(1,2)**r
                assert contribution >= F(20-d-2*bad,32)
    assert F(9,16)==F(1,2)+F(1,4)**2
    print("coefficients verified")


def windows(n,cycle,s):
    """Return the real and accepting positions of each window."""
    length=2*s+1
    if cycle:
        assert n>=length
    modulus=n if cycle else n+2*s
    W=[tuple((i+j)%modulus for j in range(length)) for i in range(n)]
    return W,[set(w[1::2]) for w in W],modulus


def local_probability(n,cycle,s=2):
    W,A,_=windows(n,cycle,s)
    W=list(map(frozenset,W))
    neighbors=[frozenset(j for j in range(n) if W[i]&W[j]) for i in range(n)]

    @lru_cache(None)
    def probability(T):
        if not T:
            return F(1)
        # Split independent sets of windows before conditioning again.
        first=next(iter(T))
        seen,stack={first},[first]
        while stack:
            for u in neighbors[stack.pop()] & T - seen:
                seen.add(u)
                stack.append(u)
        if len(seen)<len(T):
            return probability(frozenset(seen))*probability(T-seen)
        U=frozenset().union(*(W[i] for i in T))
        total=F(0)
        for z in U:
            hit=frozenset(i for i in T if z in W[i])
            if all(z in A[i] for i in hit):
                total+=probability(T-hit)
        return total/len(U)
    return probability


def joint_probability(black,s=2):
    """A component is (cycle, sequence_of_vertices), using any hashable vertices."""
    where={}
    laws=[]
    for i,(cycle,seq) in enumerate(black):
        laws.append(local_probability(len(seq),cycle,s))
        for j,v in enumerate(seq):
            assert v not in where
            where[v]=i,j
    @lru_cache(None)
    def joint(labels):
        groups=defaultdict(set)
        for v in labels:
            i,j=where[v]
            groups[i].add(j)
        return prod((laws[i](frozenset(T)) for i,T in groups.items()),start=F(1))
    return joint


def path_alpha(weights):
    prev,cur=0,0
    for w in weights:
        prev,cur=cur,max(cur,prev+w)
    return cur


def cycle_alpha(weights):
    return max(path_alpha(weights[1:]),weights[0]+path_alpha(weights[2:-1]))


def expected_white(cycle,weights,labels,joint):
    """Exact expected weighted independence number for a white path or cycle."""
    n=len(weights)
    assert len(labels)==n-1+int(cycle)
    total=F(0)
    def event(inside,ends):
        ends=sorted(ends)
        value=F(0)
        for k in range(len(ends)+1):
            for subset in combinations(ends,k):
                needed=frozenset(labels[j] for j in inside+list(subset))
                value+=(-1)**k*joint(needed)
        assert 0<=value<=1
        return value
    for start in range(n):
        for length in range(1,(n if cycle else n-start)+1):
            inside=[(start+i)%n for i in range(length-1)]
            ends=set()
            if cycle or start>0:
                ends.add((start-1)%n)
            if cycle or start+length<n:
                ends.add((start+length-1)%n)
            path=[weights[(start+i)%n] for i in range(length)]
            total+=path_alpha(path)*event(inside,ends)
    if cycle:
        total+=cycle_alpha(weights)*joint(frozenset(labels))
    return total


def expectation(black,white,w,s=2):
    """White components are (cycle, vertex sequence, label sequence)."""
    joint=joint_probability(black,s)
    first=F(s,2*s+1)*sum(w[v] for cycle,seq in black for v in seq)
    second=sum(expected_white(cycle,[w[v] for v in seq],labels,joint)
               for cycle,seq,labels in white)
    return first+second


def all_subsets(n):
    for k in range(n+1):
        for T in combinations(range(n),k):
            yield frozenset(T)


def enumerate_clocks(n,cycle,s=2):
    W,A,positions=windows(n,cycle,s)
    count=Counter()
    for clocks in permutations(range(positions)):
        T=frozenset(i for i in range(n) if min(W[i],key=clocks.__getitem__) in A[i])
        assert all(not {i,(i+1)%n}<=T for i in range(n-1+int(cycle)))
        count[T]+=1
    return {T:F(times,factorial(positions)) for T,times in count.items()}


def brute_white(cycle,weights,labels,T):
    n=len(weights)
    return max(sum(weights[v] for v in S) for S in all_subsets(n)
               if all(c not in T or not {i,(i+1)%n}<=S for i,c in enumerate(labels)))


def verify_clocks():
    tests=0
    for n,cycle in [(4,False),(5,True),(6,True),(7,True)]:
        law=enumerate_clocks(n,cycle)
        joint=local_probability(n,cycle)
        for subset in all_subsets(n):
            assert joint(subset)==sum(p for T,p in law.items() if subset<=T)
            tests+=1
        for is_cycle,labels in [(False,[0,2,3,0]),(True,[0,1,2,3,1])]:
            weights=[F(1,2),F(2,3),F(5,4),F(1),F(4,7)]
            brute=sum(p*brute_white(is_cycle,weights,labels,T) for T,p in law.items())
            assert brute==expected_white(is_cycle,weights,labels,joint)
    # Two independent sources, including a repeated label.
    law=enumerate_clocks(5,True)
    labels=[0,2,8,3,8,6]
    weights=[F(i+2,8) for i in range(6)]
    joint=joint_probability([(True,range(5)),(True,range(5,10))])
    brute=sum(p*q*brute_white(True,weights,labels,T|{v+5 for v in U})
              for T,p in law.items() for U,q in law.items())
    assert brute==expected_white(True,weights,labels,joint)
    print("joint-event subsets:",tests,"response comparisons:",9)


def verify_bipartite():
    # D has a path of length four, two short paths and an isolated vertex.
    # Repeated labels and conflicting labels are both present.
    rows=[(0,1,5),(1,2,6),(2,3,8),(3,4,5),(5,6,10),(6,7,4),(8,9,1)]
    assert len({frozenset(p) for e in rows for p in combinations(e,2)})==3*len(rows)
    V=range(11)
    sides=[([0,2,4],[1,3]),([5,7],[6]),([8],[9]),([10],[])]
    black={0,1,2,3,4,10}
    w=[F((i*3)%7+1,7) for i in V]
    labels=defaultdict(list)
    for a,b,z in rows:
        assert (a in black)==(b in black)!=(z in black)
        labels[a].append(z)
        labels[b].append(z)
    owner={v:(i,c) for i,S in enumerate(sides) for c in (0,1) for v in S[c]}
    income=F(0)
    for swap in (0,1):
        for bits in product((0,1),repeat=len(sides)):
            sample=set().union(*(S[c] for S,c in zip(sides,bits)))
            initially=set(sample)
            for v in V:
                if (v in black)==bool(swap) and not (set(labels[v])&initially):
                    sample.add(v)
            assert all(not set(e)<=sample for e in rows)
            income+=sum(w[v] for v in sample)
    income/=2**(1+len(sides))
    formula=sum(w,F(0))/2
    b=F(0)
    for v in V:
        entries={owner[z] for z in labels[v]}
        rank=len({i for i,c in entries})
        if len(entries)>rank:
            b+=w[v]
        else:
            formula+=w[v]*F(1,2**(2+rank))
    assert b>0 and formula==income
    assert formula >= (10*sum(w)-len(rows)-b)/16
    print("weighted bipartite example:",formula,"conflict weight:",b)


def layers(N,k):
    assert N in (5,25)
    base=2**(k+1)+1
    points={(0,j):2**k*base**j for j in range(N)}
    components=[]
    rows=[]
    for i in range(k):
        delta=5 if N==25 and i%2==0 else 1
        for j in range(N):
            u,v,z=(i,j),(i,(j+delta)%N),(i+1,j)
            rows.append((u,v,z))
            value,rem=divmod(points[u]+points[v],2)
            assert not rem
            points[z]=value
        for start in range(delta):
            V=tuple((i,j) for j in range(start,N,delta))
            C=tuple((i+1,j) for j in range(start,N,delta))
            components.append((True,V,C))
    components.extend((False,((k,j),),()) for j in range(N))
    return points,rows,components


def verify_family(N,k):
    points,rows,D=layers(N,k)
    by_value={x:v for v,x in points.items()}
    assert len(by_value)==len(points)==N*(k+1)
    sums=set()
    found=set()
    for a,b in combinations(points,2):
        s=points[a]+points[b]
        assert s not in sums
        sums.add(s)
        if s%2==0 and s//2 in by_value:
            found.add((frozenset((a,b)),by_value[s//2]))
    assert found=={(frozenset((u,v)),c) for u,v,c in rows}
    assert len({frozenset(p) for e in rows for p in combinations(e,2)})==3*N*k
    pos={v:(i,j) for i,(_,seq,_) in enumerate(D) for j,v in enumerate(seq)}
    if N==25:
        for cycle,seq,labels in D:
            if not cycle:
                continue
            for i in range(len(seq)):
                group=[labels[(i+t)%len(seq)] for t in range(5)]
                for a,b in combinations(group,2):
                    A,x=pos[a]
                    B,y=pos[b]
                    if A==B:
                        assert min(abs(x-y),len(D[A][1])-abs(x-y))>=5
    w={v:1 for v in points}
    for weighted in (False,True):
        if weighted:
            w={v:F(1+(3*v[0]+5*v[1])%7,7) for v in points}
        result=F(0)
        for swap in (0,1):
            black=[(cycle,seq) for cycle,seq,_ in D if seq[0][0]%2==swap]
            white=[C for C in D if C[1][0][0]%2!=swap]
            result+=expectation(black,white,w)/2
        if N==25:
            assert result>=F(3473,6250)*sum(w.values())
        elif not weighted:
            assert result==F(5*(k-1),2)+(2+F(11179,3125))/2+F(7,2)
        if not weighted:
            print("width, rounds, n, m, optimal-response expectation:",N,k,len(points),len(rows),result)


if __name__=='__main__':
    verify_numbers()
    verify_clocks()
    verify_bipartite()
    for N in (5,25):
        for k in (2,3,6):
            verify_family(N,k)
