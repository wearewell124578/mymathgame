"""Numerical checks for Erdos 757 draft 31. Use Python 3.10+ without -O.
This enumerates necessary parameter conditions, not all hypergraphs.
"""
from typing import NamedTuple
from itertools import product

if not __debug__:
    raise SystemExit("Assertions required.")


class Part(NamedTuple):
    n: int
    d: int
    tau: int

    @property
    def D(self): return self.n*4 - self.tau*9

    @property
    def P(self): return 22*self.n - 9*self.d - 48*self.tau

    def viable(self):
        m = self.n-self.d
        assert 3*self.P == 2*self.n+16*self.D-27*self.d
        assert (self.P-self.d)%2 == 0
        if not (self.d>=2 and 1<=self.tau<=m and self.D>=0 and self.P>=self.d-2):
            return False
        if m==1:return self.n==3
        return self.n>=5 and m*3>=self.n


def cuts(k):
    # Order matters. Allow even fewer savings than the proof requires.
    for d,n in product(range(2,2+k), range(3,61)):
        for u in range(1,4*n//9+1):
            A=Part(n,d,u)
            if not A.viable():continue
            for v in range(max(1,27-u),4*(61+k-n)//9+1):
                B=Part(61+k-n,3+k-d,v)
                if not B.viable():continue
                s=u+v-27
                assert A.D+B.D==1+4*k-9*s
                assert A.P+B.P==19+13*k-48*s
                assert s==0
                yield A,B


def small():
    assert Part(61,3,27).P==19
    assert Part(61,4,27).P==10
    assert 13-39-27+48<0
    # Potential after deleting one usable vertex of degree j.
    for j in range(2,5):
        assert 8+35-9*j<26 and 13+35-9*j<31
        if j>=3:assert 9+35-9*j-13<=4
    for n in (30,54):
        X=Part(n,3,(22*n-36)//48)
        assert X.P==9
        L=Part(n-3,2,X.tau-1)
        assert L.P==0 and L.n not in (3,10)
    for A,B in cuts(1):
        if B.P<26 or B.D<4:continue
        assert A.P<=6 and A.n>3
        if B.P>=31:assert A.P==0 and A.n==27


def crossing():
    F=[(A,B) for A,B in cuts(2) if min(A.n,B.n)>3 and B.P>=31 and B.D>=4]
    assert all(A.P<=14 for A,B in F)
    for A,B in F:
        if A.P<=1:
            assert A.P==A.d-2
            if A.n==7*A.d-11:
                assert (A.n,B.n,B.P,B.D)==(10,53,44,5)
                assert Part(B.n-2,2,B.tau).D<0
        else:
            assert B.P-22<=21 and B.P-31<=12
        if A.P>=9:
            if B.P-22>=13 and B.d>=3:
                # C after the isolated leaf contact is removed.
                C=Part(B.n-2,B.d-1,B.tau)
                assert C.P==B.P-35==10-A.P
                if C.P>=0:
                    assert (A.P,C.d,C.P)==(10,2,0)
                    assert C.n in (27,51)
            if A.P==9:assert A.d==3 and A.n in (30,54)
        if A.P>=10:
            assert B.P-31<=4 and B.P-22<=13
        if A.P==14:
            assert A.n in (8,32) and B.n in (31,55)
            assert Part(B.n-1,B.d,B.tau).P==9
            assert Part(B.n-1,B.d+1,B.tau).P==0
    print("crossing preliminary rows",len(F))
    for p in (0,1,9,10,14):
        print("P",p,[(A.n,B.n) for A,B in F if A.P==p])


def same_side():
    F=[(T,J) for T,J in cuts(2) if T.d==2 and T.n>3 and J.n>3 and J.D>=2]
    mixed=[T.n for T,J in F if T.P>=22 and J.P>=22 and T.D>=4 and J.D>=4]
    assert mixed==[28]
    rows=[(T,J) for T,J in F if 26<=T.P<=32 and 4<=T.D<=7]
    print("unavailable on tight side",[(T.n,T.tau,T.P,T.D,J.n,J.P) for T,J in rows])
    assert {T.n for T,J in rows}=={13,24,26,35,37}
    other=[(T,J) for T,J in F if J.P>=26 and J.D>=4]
    assert {T.n for T,J in other if T.P<=4}=={14,25,27}
    assert {T.n for T,J in other if T.P==6}=={12,36}
    result=[]
    for T,J in rows:
        if T.n==26:
            assert Part(T.n+1,2,T.tau+1).P==0
        elif T.n==13:
            assert Part(T.n-2,2,T.tau-1)==Part(11,2,4)
        else:
            assert Part(J.n-1,2,J.tau).P in {0,2,4}
            for k in range(2,9):
                R=Part(J.n-2,1+k,J.tau-1)
                assert R.P==J.P+22-9*k<=21
                if k==2:assert (R.n,R.n-R.d,R.tau) in {(37,34,16),(26,23,11),(24,21,10)}
                elif k==3:assert R.P<=12 and R.d==4
                else:assert R.P<=3
            result.append((T.n,T.tau,J.n,J.tau,'T'))
    for T,J in other:
        if T.P<=4:
            if T.n==27:
                assert T.P==0
                continue
            K=Part(T.n-1,2,T.tau-1)
            assert K.n in (13,24) and K.P==T.P+26
            if K.n==24:
                result.append((T.n,T.tau,J.n,J.tau,'J'))
        else:
            H=Part(J.n+1,3,J.tau+1)
            assert J.P<=39 and H.P==19-T.P<=13
            if H.P==13 and H.n!=52:
                result.append((T.n,T.tau,J.n,J.tau,'J'))
    print("final numerical screen",sorted(result))
    assert sorted(result)==[(24,10,39,17,'T'),(25,11,38,16,'J'),(35,15,28,12,'T'),
                            (36,16,27,11,'J'),(37,16,26,11,'T')]


if __name__=="__main__":
    small()
    crossing()
    same_side()
    print("CHECKS PASSED")
