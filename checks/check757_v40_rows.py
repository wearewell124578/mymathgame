"""Erdos #757, two-row reduction. Python 3.10+."""
from itertools import combinations, product

A,B=range(3),range(3,6)
rows=[set(A),set(B)]
cols=[{i,i+3} for i in range(3)]
all6=set(range(6))

def check(table):
    # Positions 0,1,2 and 3,4,5 are A and B. Hit sets specify
    # which external requirements have already been met.
    for edges,hits,picks in table:
        assert all(set(picks)&t for t in rows+cols)
        assert all(set(picks)&set(e) for i,e in enumerate(edges) if i not in hits)
        assert len(set(picks))==len(picks)==3

def verify_slots():
    # Slots are represented by the subset of the six arms in which they occur.
    # A repeated slot uses 2/3 arms, no pair of arms can have two common slots.
    candidates=[frozenset(s)for k in (2,3)for s in combinations(range(6),k)]
    def generate(start=0,R=(),used=(0,)*6):
        yield R+tuple(frozenset({i})for i in range(6)for _ in range(2-used[i]))
        for j in range(start,len(candidates)):
            p=candidates[j]
            if any(used[i]==2 for i in p)or any(len(q&p)>1 for q in R):continue
            yield from generate(j+1,R+(p,),tuple(x+(i in p) for i,x in enumerate(used)))
    def spans(s):return len({i%3 for i in s})>1
    def invalid(hit,extra):
        # Suppose the K cover hits the listed arms at cost b+extra.
        # Restore missing arms and both rows. Below b+4 all completions are
        # forbidden, at b+4 only those picking from all three columns are.
        for k in range(5-extra):
            for chosen in combinations(range(6),k):
                T=set(chosen)
                if not all(row&T for row in rows)or (all6-hit)-T:continue
                if k+extra<4 or all(c&T for c in cols):return True
        return False
    bad={(frozenset(p),e):invalid(set(p),e)for k in range(7)
         for p in combinations(range(6),k)for e in (0,1,2)}
    for s in candidates:
        if spans(s):assert bad[s,0]
        if len({x%3 for x in s})==3 and s&rows[0] and s&rows[1]:
            assert bad[s,1]
    for a,b in combinations(cols,2):
        assert bad[frozenset(a|b),1]
    counts=[0]*7
    for S in generate():
        counts[0]+=1
        X={i for i,s in enumerate(S)if spans(s)}
        common={i for i,s in enumerate(S)if set(s)in cols}
        if not X:
            if len(common)<2:assert sum(len(s)==1 for s in S)>9
            if len(common)==2:assert sum(len(s)==1 for s in S)+2>9
            continue
        counts[1]+=1
        # Only cross-column slots have to be isolated. Here all others have
        # degree at most one, the hypothesis in section 5.2.
        if 35*len(X)>126 or any(bad[S[x],1]for x in X):continue
        forbidden={i for i,s in enumerate(S)if any(bad[S[x]|s,1]for x in X)}
        if len(common)>=2:forbidden|=common
        if len(X)>1:
            # K minus all cross-column slots has g <= 56. Its remaining
            # unavailable vertices are isolates, each costing 35.
            assert 35*len(X|forbidden)>126
            counts[2]+=1
            continue
        if len(forbidden-X)>=4:continue
        defect=sum(3-len(s)-(0 if i in X else 1)
                   for i,s in enumerate(S))
        if defect>9:continue
        counts[3]+=1
        c=S[next(iter(X))]
        assert len(c)==2 and common
        k=next(i for i in range(3)if not c&cols[i])
        if frozenset(cols[k])in S:
            counts[4]+=1
            z=S.index(frozenset(cols[k]))
            assert z in forbidden
            if len(common)==1:assert defect+1>9
            for s,t in product(S,repeat=2):
                if c==s or c==t or s==t:continue
                if {next(iter(s))%3,next(iter(t))%3}==set(range(3))-{k}:
                    assert bad[S[z]|s|t,1]
        else:
            counts[5]+=1
            assert len(common)==1 and defect==9
            z=S[next(iter(common))]
            assert bool(c<=rows[0])!=bool(c<=rows[1])
            opposite=3 if c<=rows[0] else 0
            y=frozenset({k+opposite})
            assert all(i in forbidden for i,s in enumerate(S)if s==y)
            assert sum(bad[y|z|s,1]for s in S if s!=c and s!=y and s!=z)>=5
    assert counts[3]==counts[4]+counts[5] and min(counts[:6])>0
    print("slot partitions / cross / multiple / surviving / common k / other:",
          *counts[:6])
    for n,d,t,g in [(28,4,12,8),(35,5,15,10),(39,4,17,12)]:
        e=lambda n,d,t:59*n-24*d-129*t
        b=t-4
        assert e(n,d,t)==g
        assert e(n-6,d+2,b)==g+114<=126
        assert e(n-7,d+3,b-1)==g+160<=172
        assert e(n-6,d+3,b)==g+90<=102
        assert e(n-8,d+4,b-1)==g+77<=89
    assert 172-94<83 and 172-83<=89 and 172-83-59<35
    assert 126-94<=32 and 126-118<=8 and 32+46<84
    print("diagonal deletion and component budgets: OK")

def run():
    assert __debug__
    entries={}
    for ell in range(2):
        for r in range(4-ell):
            limit=3+max(1,3-ell-r)
            over=lambda s:12-402+24*(ell+r)+129*s
            entries[ell,r]=[(s,over(s)) for s in range(limit) if over(s)>=0]
    assert entries=={(0,0):[(4,126),(5,255)],(0,1):[(3,21),(4,150)],
                     (0,2):[(3,45)],(0,3):[(3,69)],(1,0):[(3,21),(4,150)],
                     (1,1):[(3,45)],(1,2):[(3,69)]}
    total=0
    for leaf in (set(),{0}):
        for r in (2,3):
            for E in combinations([(a,b)for a,b in product(A,B) if a+3!=b and a not in leaf],r):
                used=set().union(*E)
                if len(used)<2*r: continue
                total+=1
                sides=E+tuple((x,) for x in sorted(all6-used-leaf))
                def possible(i,budget):
                    for p in map(set,combinations(range(6),budget)):
                        if all(t&p for t in rows+(cols if budget==3 else [])) and all(
                            j==i or p&set(e) for j,e in enumerate(sides)):
                            return True
                    return False
                if r==3:
                    assert all(possible(i,2) for i in range(3))
                else:
                    assert possible(None,3) or sum(possible(i,3)*(len(e)==2 and 1 or 2)
                                                    for i,e in enumerate(sides))>=2
    check([([(1,3),(2,),(4,),(5,)],{3},(2,4,3)),
           ([(1,5),(2,),(3,),(4,)],{3},(2,3,1))])
    E=[(0,4),(1,),(2,),(3,),(5,)]
    check([(E,{2,3},(0,1,5)),(E,{2,0},(1,3,5)),(E,{4,1},(3,4,2)),
           (E,{4,0},(3,1,2))])
    assert 80-35 < 59 and 3*35+59>150
    E=[(1,),(2,),(3,),(4,),(5,)]
    check([(E,{0,4},(2,3,4)),(E,{1,3},(1,3,5)),(E,{3,4},(1,2,3))])
    assert 150+35+24-129==80<83
    print("s/g table, multi-cross cases (%d), both repair tables: OK"%total)
    verify_slots()

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions.")
    run()
