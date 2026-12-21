"""A433 author cold replay; Python standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

A=run_path(str(Path(__file__).with_name("t-tool-2026-cat0-twin-quartet-certificates.py")))
core,mini,recognize,terms,box,lim,four=(A[k] for k in (
    "twin_compression","quartet_min","classify","quad_terms","box_upper",
    "four_point_distortion_squared","four_point_table"))


def table(n,fn):
    Q=[[F(0)]*n for _ in range(n)]
    for i,j in combinations(range(n),2):
        Q[i][j]=Q[j][i]=F(fn(i,j))
    return Q


def expand_axis(counts,inside,cross):
    T=[i for i,m in enumerate(counts) for _ in range(m)]
    return table(len(T),lambda a,b:inside[T[a]] if T[a]==T[b] else cross[T[a]][T[b]])


def evaluate(Q,expr):
    return sum(Q[i][j]*w for i,j,w in expr)


def exact_quadratics():
    R=Random(433910)
    N=0
    for _ in range(120):
        Q=table(4,lambda i,j:R.randrange(1,100))
        for q in ((0,1,2,3),(0,2,1,3),(0,3,1,2),(0,1,2,2)):
            d,s,t=mini(Q,*q)
            assert d==evaluate(Q,terms(*q,s,t))
            for aa,bb in product(range(7),repeat=2):
                assert d<=evaluate(Q,terms(*q,F(aa,6),F(bb,6)))
            N+=1
    return N


def cloning_controls():
    c=[[0,10,2],[10,0,4],[2,4,0]]
    # Non-tree: A1,A2,B1,C unique largest opposing sum.
    x,y=A['sqrt_box'](2)
    a,b=A['sqrt_box'](10)
    assert 2*x+2>b+y
    for a,b in product((2,3,7,9),(2,4,5,11)):
        Q=expand_axis([a,b,1],[8,4,0],c)
        ans=recognize(Q)
        assert ans["status"]=="yes" and len(ans["core"])==5
        assert sorted(map(len,ans["groups"]))==sorted((a,b,1))
    # Certified real CAT(0) family from axis product and Euclidean centers.
    R=Random(910433)
    for _ in range(80):
        sizes=[R.randrange(2,6),R.randrange(2,8),1]
        r=[R.randrange(1,10),R.randrange(1,10),0]
        x=[R.randrange(0,6),R.randrange(7,12),R.randrange(13,19)]
        C=table(3,lambda a,b:(x[a]-x[b])**2+r[a]**2+r[b]**2)
        Q=expand_axis(sizes,[4*x*x for x in r],C)
        assert recognize(Q)["status"]=="yes"
    # One representative instead of two would give a false positive.
    bad=expand_axis([9,8],[4,4],[[0,1],[1,0]])
    no=recognize(bad)
    assert no["status"]=="no" and len(no["core"])==4 and no["slack"]<0
    assert recognize([[0,1],[1,0]])["status"]=="yes"


def distortion():
    n=0
    Q=four(3)
    half=F(1,2)
    for q in product(range(4),repeat=4):
        assert evaluate(Q,terms(*q,half,half))>=0
    ans=recognize(Q)
    assert ans["status"]=="no"
    assert evaluate(Q,terms(0,2,1,3,F(5,8),F(3,8)))==-F(1,8)
    U=[[F(109,100)*a for a in row] for row in Q]
    assert box(Q,U,[(0,2,1,3,F(5,8),F(3,8),1)])==-F(31,3200)
    for j in range(121):
        ell=1+F(j,40)
        lo,hi=lim(ell)
        assert F(1)<=lo<=hi and hi-lo<F(1,1<<52)
        cand=four(ell,hi)
        assert recognize(cand)["status"]=="yes"
        if lo>1:
            rho=max(F(1),lo-F(1,1<<30))
            s=ell/(2*ell+rho*(ell-1))
            D=four(ell)
            U=[[rho*x for x in row] for row in D]
            assert box(D,U,[(0,2,1,3,1-s,s,1)])<0
        n+=1
    assert lim(4)==(F(4,3),F(4,3))
    return n


def known_six_control():
    # Lebedeva's geometry as recalled in Toyoda Theorem 2.4.
    x=[(-1,0,0),(1,0,0),(0,-1,0),(0,1,0),
       (F(1,4),F(1,4),-1),(F(1,4),F(1,4),1)]
    e=F(1,1000)
    Q=table(6,lambda i,j:(2+e)**2 if (i,j)==(4,5) else
                 sum((a-b)**2 for a,b in zip(x[i],x[j])))
    ans=recognize(Q)
    assert ans["status"]=="unknown" and len(ans["core"])==6
    # Repeat the last twin set as six labels. Every subset up to five
    # can be certified; the distinguished reduced six-point table
    # remains unknown to this local-check tool, but is known not CAT(0).
    ids=[0,1,2,3]+[4]*6
    E=table(10,lambda i,j: Q[4][5] if ids[i]==ids[j] else Q[ids[i]][ids[j]])
    assert recognize(E)["status"]=="unknown" and len(core(E)[1])==6
    for S in combinations(range(len(E)),5):
        assert recognize([[E[i][j] for j in S] for i in S])["status"]=="yes"


def main():
    a=exact_quadratics()
    cloning_controls()
    b=distortion()
    known_six_control()
    print(a,"rational quadratic certificates and grid-control sets;",
          b,"exact four-point distortion enclosures.")
    print("96 expanded positive cores, one-representative failure, and all",
          "252 five-subsets of the known six-core clone checked.")

if __name__=="__main__":
    main()
