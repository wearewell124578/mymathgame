"""Small finite triple systems. Python 3.10+, no third-party dependencies."""
from collections import Counter
from itertools import combinations, permutations, product
from functools import lru_cache

def triples(s):
    return tuple(frozenset(map(int,t)) for t in s.split())
F = triples("012 034 056 135 246")
Q8 = triples("012 034 056 723 745 761")
K1 = triples("134 235 367 468 479 589")
K2 = triples("134 235 367 468 569 789")
Ks = K1,K2
Tens = tuple(triples("012")+K for K in Ks)
H8 = F+triples("147 257 367")

def vertices(E):
    return frozenset().union(*E)
def deg(E):
    return Counter(i for e in E for i in e)
def linear(E):
    return all(len(a&b)<=1 for a,b in combinations(E,2))
def nonadj(E,x,y):
    return x!=y and not any(x in e and y in e for e in E)
def subs(S):
    for i in range(len(S)+1):
        yield from map(frozenset,combinations(S,i))
def covers(E,C):
    return all(e&C for e in E)
def sols(E,k,S=None):
    return [frozenset(t) for t in combinations(vertices(E) if S is None else S,k)
            if covers(E,set(t))]
def opt(E):
    for i in range(len(E)+1):
        L=sols(E,i)
        if L:
            return L
@lru_cache(maxsize=100000)
def tau(E):
    if not E:
        return 0
    e=min(E,key=lambda a:len(a))
    return 1+min(tau(tuple(f for f in E if i not in f)) for i in e)
def critical(E):
    return all(tau(E[:i]+E[i+1:])<tau(E) for i in range(len(E)))
def sparse(E):
    for k in range(1,len(E)+1):
        if any(len(vertices(A))<k+2 for A in combinations(E,k)):
            return False
    return True
def config(E,n):
    # Linear {3}-graphs with degree multiset (3,2^6) or (3,3,2^6).
    if len(vertices(E))!=n or not linear(E):
        return False
    if sorted(deg(E).values())!=[2]*6+[3]*(n-6):
        return False
    if n==7:
        return True
    a,b=[x for x,d in deg(E).items() if d==3]
    return nonadj(E,a,b)
def hasF(E):
    return any(config(A,7) for A in combinations(E,5))
def interfaces(E):
    for n in range(1,1+len(E)//2):
        for I in combinations(E,n):
            yield vertices(I)&vertices(set(E)-set(I)),I
def cost(E,S,chosen):
    # Charge chosen boundary points separately from interior points.
    R=tuple(e-set(S) for e in E if not e & set(chosen))
    return 10**5 if any(not e for e in R) else tau(R)
def ext(E,p):
    return tuple(e for e in E if p not in e)
