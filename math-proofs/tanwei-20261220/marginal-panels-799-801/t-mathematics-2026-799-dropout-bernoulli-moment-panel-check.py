"""Author replay for #799/A322, standard library."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations,product
from math import prod
from pathlib import Path
import runpy
import random

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-dropout-bernoulli-moment-panel.py")))
design,graph,fail,recover,moments=(A[j] for j in ("minimum_one_dropout","graph_relation","panel_failures","recover","moments"))
dec=A["decimal"]


def true_observed(w,p,q,E,T):
    n=len(p)
    atoms=[]
    for x in product((0,1),repeat=n):
        P=prod(a if v else 1-a for v,a in zip(x,p))
        Q=prod(a if v else 1-a for v,a in zip(x,q))
        atoms.append((x,w*P+(1-w)*Q))
    m=tuple(sum(a*x[i] for x,a in atoms) for i in range(n))
    G=lambda S:{t:sum(a*prod(x[i]-m[i] for i in t) for x,a in atoms) for t in S}
    return m,G(E),G(T)


def distance(x,y):
    wx,px,qx=x; wy,py,qy=y
    err=lambda a,b:max(abs(dec(i)-dec(j)) for i,j in zip(a,b))
    return min(max(abs(dec(wx)-dec(wy)),err(px,py),err(qx,qy)),
               max(abs(1-dec(wx)-dec(wy)),err(px,qy),err(qx,py)))


def from_scale(k,s):
    return 1/(1+k*k),tuple(F(1,2)+k*a for a in s),tuple(F(1,2)-a/k for a in s)


def test_graphs():
    total=0
    for n,goal in ((4,6),(5,8),(6,8)):
        C=tuple(combinations(range(n),2))
        best=len(C)+1
        for mask in range(1<<len(C)):
            E=tuple(e for i,e in enumerate(C) if mask>>i&1)
            if all(graph((j for j in range(n) if j!=z),E)==(True,False) for z in range(n)):
                best=min(best,len(E))
            total+=1
        assert best==goal
        S=tuple(map(set,combinations(range(n),3)))
        minT=next(j for j in range(1,len(S)+1)
                  if any(not set.intersection(*T) for T in combinations(S,j)))
        assert minT=={4:4,5:3,6:2}[n]
    for n in range(4,31):
        E,T=design(n)
        assert not fail(n,E,T)
        assert (len(E),len(T))==({4:(6,4),5:(8,3)}.get(n,(n+2,2)))
    return total


def test_inverse():
    nchecks=0
    r=random.Random(799)
    for n in range(4,9):
        E,T=design(n)
        for z in range(-1,n):
            for k in (F(1),F(3,2),F(2)):
                sv=tuple(F(0) if i==z else F(r.choice((-3,-2,-1,1,2,3)),20) for i in range(n))
                w,p,q=from_scale(k,sv)
                m,d,t=true_observed(w,p,q,E,T)
                assert (m,d,t)==moments(w,p,q,E,T)
                w0,p0,q0,I=recover(m,d,t)
                assert tuple(i for i in range(n) if i!=z)==I
                assert distance((w,p,q),(w0,p0,q0))<D('1e-60')
                eps=F(1,10**14)
                eta=F(1,20)
                d1={j:a+eps*r.choice((-1,1)) for j,a in d.items()}
                t1={j:a+eps*r.choice((-1,1)) for j,a in t.items()}
                m1=tuple(x+eps*r.choice((-1,1)) for x in m)
                w0,p0,q0,I=recover(m1,d1,t1,eta=eta)
                assert tuple(i for i in range(n) if i!=z)==I
                assert distance((w,p,q),(w0,p0,q0))<10000*dec(eps)
                nchecks+=1
    return nchecks


def test_negatives():
    n=4
    T=tuple(combinations(range(n),3))
    s=(F(1,10),)*n
    P=from_scale(F(1),s)
    Q=from_scale(F(1),(F(1,5),F(1,20),F(1,5),F(1,20)))
    E=((0,1),(1,2),(2,3))
    assert distance(P,Q)>0 and true_observed(*P,E,T)==true_observed(*Q,E,T)
    E=((0,1),(2,3))
    Q=from_scale(F(1),s[:2]+tuple(-i for i in s[2:]))
    assert distance(P,Q)>0 and true_observed(*P,E,T)==true_observed(*Q,E,T)
    E=tuple(combinations(range(n),2))
    s=(F(0),)+s[1:]
    T=((0,1,2),)
    P=from_scale(F(1),s); Q=from_scale(F(2),s)
    assert distance(P,Q)>0 and true_observed(*P,E,T)==true_observed(*Q,E,T)


def test_margin():
    E,T=design(5)
    k=F(101,100)
    t=abs(k-1/k)
    for a in (10,30,100,300,1000):
        u=F(1,a)
        s=(u,)*5
        P=from_scale(F(1),s); Q=from_scale(k,s)
        m,p,b=true_observed(*P,E,T); M,q,d=true_observed(*Q,E,T)
        assert (m,p)==(M,q)
        assert max(abs(b[j]-d[j]) for j in b)==t*u**3
        assert distance(P,Q)>=dec(t)/5
    for n in range(4,20):
        E,T=A["unbalanced_minimal"](n)
        assert len(E)==1 and len(T)==n and A["unbalanced_ranks"](n,E,T)==(n+1,n)
        assert A["unbalanced_ranks"](n,(),T)==(n,n)


if __name__=="__main__":
    with localcontext() as ctx:
        ctx.prec=80
        k=test_graphs()
        p=test_inverse()
        test_negatives()
        test_margin()
        print("PASS #799/A322:",k,"exhaustive labeled graphs; 27 panel sizes;",
              p,"true-atom exact/noisy mixtures; 3 exact nonidentifiability controls;",
              "5 margin pairs and 16 unbalanced minimum-rank panels.")
