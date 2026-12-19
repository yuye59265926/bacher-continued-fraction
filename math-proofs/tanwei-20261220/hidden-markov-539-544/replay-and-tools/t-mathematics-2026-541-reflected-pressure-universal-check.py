"""Author exact replay for #541. Beside this file put A62/A63/A64
as reversible_memory.py, entropy_pressure.py and reflected_pressure.py.
"""
from fractions import Fraction as Q
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations,permutations,product
import json
import sys
from unittest.mock import patch

from entropy_pressure import PressureAudit
from reversible_memory import ReversibleMemory
from reflected_pressure import ReflectedPressure,main


def model6(sparse=False):
    A=((2,3,3),(3,5,6),(3,6,9));B=((20,2,2),(2,14,2),(2,2,10))
    if not sparse:
        arrays=[A[i]+B[i] for i in range(3)]+[B[i]+A[i] for i in range(3)]
        return [[Q(x,32) for x in t] for t in arrays],[Q(1,6)]*6,(0,0,0,1,1,1)
    L=((11,2),(2,10));K=((2,1),(1,3));M=((8,2),(2,6));O=((0,0),(0,0))
    arrays=[L[i]+K[i]+O[i] for i in range(2)]+[K[i]+M[i]+K[i] for i in range(2)]+[O[i]+K[i]+L[i] for i in range(2)]
    return [[Q(x,16) for x in t] for t in arrays],[Q(1,6)]*6,(0,0,1,1,2,2)


def matmul(A,B):
    return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]


def trace(M):
    return sum(M[i][i] for i in range(len(M)))


def det_by_perm(A):
    d=len(A)
    ans=Q(0)
    for p in permutations(range(d)):
        inv=sum(p[i]>p[j] for i,j in combinations(range(d),2))
        q=Q((-1)**inv)
        for i,j in enumerate(p):
            q*=A[i][j]
        ans+=q
    return ans


def direct(P,idx,w,r):
    z=idx[w[0]]
    M=[[Q(i==j) for j in z] for i in z]
    for a,b in zip(w,w[1:]):
        M=matmul(M,[[P[i][j] for j in idx[b]] for i in idx[a]])
    I=list(combinations(range(len(idx[w[0]])),r))
    J=list(combinations(range(len(idx[w[-1]])),r))
    return [[det_by_perm([[M[i][j] for j in y] for i in x]) for y in J] for x in I]


def hs(A):
    return sum(x*x for row in A for x in row)


def checks():
    words=doublings=trace_sums=intervals=0
    for sparse,r,q in ((False,2,3),(False,3,1),(True,2,3)):
        P,pi,lab=model6(sparse)
        m=ReversibleMemory(P,pi,lab)
        a=ReflectedPressure(m,r,q)
        idx={b:tuple(i for i,c in enumerate(lab) if c==b) for b in m.symbols}
        assert all(len(m.basis[b])==len(idx[b]) for b in m.symbols)
        if sparse:
            assert m.prob((0,2))==0
            assert a.term((0,2))==0
            try:
                a.interval(2)
            except ValueError:
                pass
            else:
                raise AssertionError("positive-only interval allowed a sparse model")
        else:
            assert m.order()=="infinite"
            assert m.ranks[0,0]==2 and m.ranks[0,1]==3
        weights={}
        depth=5 if sparse else 7
        for k in range(1,depth+1):
            coeff={}
            expected=Q(0)
            for w in product(m.symbols,repeat=k):
                W=direct(P,idx,w,r)
                p=m.prob(w)
                val=hs(W)/p**q if p else Q(0)
                assert a.term(w)==val
                expected+=val
                coeff[w]=W,p
                words+=1
            assert sum(a.terms(k))==expected
            weights[k]=expected,coeff
            if k>=2 and not sparse:
                F=a.interval(k,90,30)
                assert F["sum_lower"]<=expected<=F["sum_upper"]
                assert F["rho_lower"]**(k-1)*a.reflection_sum <= expected
                assert (F["rho_upper"]**k >= expected*a.cross_bound/a.alpha**q or
                        F["rho_upper"]**(k-1) >= expected*a.merge_upper)
                intervals+=1
        for n in range(2,(depth+1)//2+1):
            W,coeff=weights[n]
            W2=weights[2*n-1][0]
            sums=Q(0)
            joined=Q(0)
            for b in m.symbols:
                args=[(L,p) for w,(L,p) in coeff.items() if w[-1]==b and p]
                d=len(a.slots[b])
                Qb=[[Q(0) for j in range(d)] for i in range(d)]
                for L,p in args:
                    H=matmul(zip(*L),L)
                    for i,j in product(range(d),repeat=2):
                        Qb[i][j]+=H[i][j]/p**q
                direct_trace=trace(matmul(Qb,Qb))
                actual=sum(hs(matmul(L,[list(row) for row in zip(*N)]))/(p*p2)**q
                           for (L,p),(N,p2) in product(args,repeat=2))
                assert actual==direct_trace
                trace_sums+=1
                sums+=direct_trace
                cap=1/min(pi[i] for i in idx[b])
                if a.alpha:
                    cap=min(cap,a.beta/(a.alpha*sum(pi[i] for i in idx[b])))
                joined+=direct_trace/cap**q
            assert W2>=joined>=W*W/a.reflection_sum
            doublings+=1
    return words,doublings,trace_sums,intervals


def boundary_and_cli():
    p=[[Q(x,20) for x in row] for row in ((9,6,5),(6,4,10),(5,10,5))]
    model=ReversibleMemory(p,[Q(1,3)]*3,[0,0,1])
    assert model.order()==2
    got=ReflectedPressure(model).interval(2)
    assert got["rho_lower"]==got["rho_upper"]==0
    P,pi,lab=model6()
    model=ReversibleMemory(P,pi,lab)
    try:
        PressureAudit(model)
    except ValueError:
        pass
    else:
        raise AssertionError("the old 2D pressure tool accepted a 3D singular case")
    payload=json.dumps(dict(P=[[str(x) for x in row] for row in P],pi=list(map(str,pi)),labels=lab))
    old=sys.argv
    try:
        sys.argv=["reflected_pressure.py","virtual.json","5","--bits","90","--root-bits","20"]
        buf=StringIO()
        with patch("builtins.open",return_value=StringIO(payload)),redirect_stdout(buf):
            main()
        want=ReflectedPressure(model).interval(5,90,20)
        actual=json.loads(buf.getvalue())
        assert actual=={a:str(x) if isinstance(x,Q) else x for a,x in want.items()}
    finally:
        sys.argv=old
    interval=ReflectedPressure(model).interval(10,128,24)
    print("6-state k=10 certified root base interval",interval["rho_lower"],interval["rho_upper"])


def nonrev_polynomial():
    """Positive nonreversible reset model: exact exterior Jordan identity."""
    u=(2,2,3); v=(4,2,-4); w=(14,-20,4)
    dot=lambda x,y:sum(a*b for a,b in zip(x,y))
    assert dot(u,v)==dot(u,w)==dot(v,w)==0 and sum(v)*sum(w)!=0
    lam,r,e=Q(4,5),Q(1,5),Q(1,10000)
    A=[[r*(i==j)+(lam-r)*Q(u[i]*u[j],17)+e*v[i]*w[j]
        for j in range(3)] for i in range(3)]
    col=[1-sum(v) for v in zip(*A)]
    P=[row+[1-sum(row)] for row in A]+[col+[1-sum(col)]]
    assert all(x>0 for row in P for x in row)
    assert all(sum(row)==1 for row in P) and all(sum(col)==1 for col in zip(*P))
    assert any(P[i][j]!=P[j][i] for i,j in product(range(4),repeat=2))
    try:
        ReversibleMemory(P,[Q(1,4)]*4,[0,0,0,1])
    except ValueError as exc:
        assert str(exc)=="detailed balance fails"
    else:
        raise AssertionError("regularity theorem applied to a nonreversible chain")
    ones=[[Q(1)] for i in range(3)]
    for G in (A,[list(t) for t in zip(*A)]):
        x=matmul(G,ones)
        y=matmul(G,x)
        H=[[z[0] for z in row] for row in zip(ones,x,y)]
        assert det_by_perm(H)!=0
    M=[[Q(i==j) for j in range(3)] for i in range(3)]
    I=list(combinations(range(3),2))
    for j in range(1,33):
        M=matmul(M,A)
        N=[[det_by_perm([[M[i][l] for l in y] for i in x]) for y in I] for x in I]
        sharp=(lam*r)**(2*j)*(2+(j*e/r)**2*dot(v,v)*dot(w,w))+r**(4*j)
        assert hs(N)==sharp
        p=sum(sum(row) for row in M)/4
        assert lam**j/2<p<lam**j
        assert hs(N)/p**3>=Q(j*j,10**6)*(r*r/lam)**j
    return 32


if __name__=="__main__":
    print("%d independent exterior word weights; %d doubling bounds; %d complete trace sums; %d outward intervals"%checks())
    boundary_and_cli()
    print("one finite-memory zero check, one scope comparison, one CLI test")
    print(f"{nonrev_polynomial()} exact Jordan exterior checks for a positive nonreversible contrast")
