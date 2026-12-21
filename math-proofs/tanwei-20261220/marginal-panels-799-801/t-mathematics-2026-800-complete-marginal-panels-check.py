"""Author cold replay for #800/A323. Standard library only."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
import runpy
from decimal import localcontext,Decimal as D

ROOT=Path(__file__).parent
A=runpy.run_path(str(ROOT/"t-tool-2026-complete-marginal-panels.py"))
B=runpy.run_path(str(ROOT/"t-tool-2026-dropout-bernoulli-moment-panel.py"))
opt=A["min_panels"]
make=A["make_panels"]
bad=A["first_obstruction"]


def exhaustive_small():
    searched=0
    for n,k,r in ((4,3,0),(4,3,1),(5,3,1),(6,3,1),(5,4,2),
                  (6,4,1),(6,4,2),(7,4,2),(7,5,3),(8,5,3)):
        U=tuple(combinations(range(n),k))
        t=opt(n,k,r)
        for j in range(t):
            for V in combinations(U,j):
                assert bad(n,r,V) is not None,(n,k,r,V)
                searched+=1
        assert bad(n,r,make(n,k,r)[0]) is None
    return searched


def many_designs():
    cases=0
    masks=0
    modes=set()
    for k in range(3,14):
        for n in range(k,min(k+15,26)):
            for r in range(min(n-3,k-2)+1):
                V,C=make(n,k,r)
                assert len(V)==opt(n,k,r) and len(set(V))==len(V)
                assert set().union(*(set(B) for B in V))==set(range(n))
                assert all(len(B)==k for B in V)
                modes.add(C["mode"])
                cases+=1
                if n<=16 and r<=4:
                    assert bad(n,r,V) is None,(n,k,r,V)
                    masks+=1
                if C['mode']=='cyclic':
                    t=len(V); c=C["core"]; edges=C["edges"]
                    if t<=12:
                        for S in range(1,1<<(t-1)):
                            # Nonempty proper side omitting its final vertex.
                            cross=sum(((S>>i)^(S>>j))&1 for i,j in edges)
                            assert cross>=r+1-c
    assert modes=={'single','common-star','two-overlap','four-omissions','cyclic'}
    return cases,masks


def from_scale(k,s):
    return 1/(1+k*k),tuple(F(1,2)+k*a for a in s),tuple(F(1,2)-a/k for a in s)


def observe(lam,p,q,panels):
    return tuple((B,{x:lam*prod(p[i] if z else 1-p[i] for i,z in zip(B,x))+
                            (1-lam)*prod(q[i] if z else 1-q[i] for i,z in zip(B,x))
                    for x in product((0,1),repeat=len(B))}) for B in panels)


def actual_examples():
    exact=0
    with localcontext() as c:
        c.prec=80
        for n,k,r in ((4,3,1),(5,3,1),(8,4,2),(9,5,3),(7,4,0),(8,5,2)):
            P,_=make(n,k,r)
            for Z in combinations(range(n),r):
                s=tuple(F(0) if i in Z else F((-1)**i,12) for i in range(n))
                for y in (F(1),F(3,2)):
                    w,p,q=from_scale(y,s)
                    J=observe(w,p,q,P)
                    m,C,K=A["reduce_tables"](n,J)
                    assert (m,C,K)==B["moments"](w,p,q,tuple(C),tuple(K))
                    z,a,b,I=B["recover"](m,C,K)
                    if s[I[0]]<0:
                        w,p,q=1-w,q,p
                    error=max(abs(z-B["decimal"](w)),
                              max(abs(x-B["decimal"](y)) for x,y in zip(a,p)),
                              max(abs(x-B["decimal"](y)) for x,y in zip(b,q)))
                    assert error<D('1e-60')
                    exact+=1
    s=(F(1,10),)*6
    b=s[:3]+tuple(-v for v in s[3:])
    P=((0,1,2),(3,4,5))
    assert observe(*from_scale(F(1),s),P)==observe(*from_scale(F(1),b),P)
    s=(F(1,10),)*3+(F(0),)
    P=((0,1,3),(0,2,3),(1,2,3))
    assert bad(4,1,P)==((3,),((0,1,2),),2)
    assert observe(*from_scale(F(1),s),P)==observe(*from_scale(F(2),s),P)
    # Full table TV version of the cubic margin obstruction.
    sets=(tuple(range(4)),tuple(range(1,5)))
    tau=F(101,100)-F(100,101)
    for j in (12,100,1000,10000):
        eta=F(1,j)
        sx=(eta,)*5
        X=from_scale(F(1),sx)
        Y=from_scale(F(101,100),sx)
        J=observe(*X,sets); K=observe(*Y,sets)
        for (_,P),(_,Q) in zip(J,K):
            tv=sum(abs(P[x]-Q[x]) for x in P)/2
            assert 0<tv<=100*tau*eta**3
        assert abs(X[0]-Y[0])>=tau/5
    return exact


if __name__=="__main__":
    e=exhaustive_small()
    p,m=many_designs()
    a=actual_examples()
    print("PASS #800/A323:",e,"exhausted suboptimal panel collections;",
          p,"constructed designs;",m,"exhaustive support replays;",
          a,"genuine full-table reconstructions 2 full-table collisions, and 4 full-TV margin pairs.")
