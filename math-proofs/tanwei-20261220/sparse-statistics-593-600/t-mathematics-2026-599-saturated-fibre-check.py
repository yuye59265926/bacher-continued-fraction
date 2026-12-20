"""Author replay #599/A122. Companion saturated_fibre.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from random import Random

from saturated_fibre import (det,diff,dot,four_cross_ratio,harmonic_blowup_pair,
                             quotient_line,rational_interleaved,saturated_fibre,saturated_line_fibre,tangent)


def proj(law,n):
    out=defaultdict(F)
    for x,p in law.items():
        out[dot(n,x)]+=p
    return dict(out)


def warp(v,A,b):
    return tuple(dot(row,v)+c for row,c in zip(A,b))


def geometry(Y,X):
    poly=tuple(v for y,x in zip(Y,X) for v in (y,x))
    n=len(poly)
    E=tuple(diff(poly[(i+1)%n],poly[i]) for i in range(n))
    D=det(E[0],E[1])
    assert D!=0 and all(det(E[i],E[(i+1)%n])==D for i in range(n))
    for i,e in enumerate(E):
        for r in range(1,n//2):
            a,b=E[(i-r)%n],E[(i+r)%n]
            assert det(e,(a[0]+b[0],a[1]+b[1]))==0
    return n


def positive():
    rng=Random(599)
    maps=extrema=edges=0
    for m in (2,3,4,6):
        for t in (F(1,19),F(2,17),F(3,19),F(1,5),F(3,13)):
            Y,X,N=rational_interleaved(m,t)
            for _ in range(5):
                A=((rng.randrange(1,8),rng.randrange(-6,7)),
                   (rng.randrange(-6,7),rng.randrange(1,8)))
                if not det(*A):
                    A=((1,3),(2,5))
                b=(F(rng.randrange(-20,20),7),F(rng.randrange(-30,30),17))
                yy=tuple(warp(v,A,b) for v in Y)
                xx=tuple(warp(v,A,b) for v in X)
                poly=tuple(v for y,x in zip(yy,xx) for v in (y,x))
                nn=tuple(tangent(diff(poly[i+1],poly[i])) for i in range(m))
                w=tuple(rng.randrange(1,60) for _ in range(m))
                law={v:F(p,sum(w)) for v,p in zip(yy,w)}
                f=saturated_fibre(law,nn)
                assert f.maximum_step==min(law.values()) and set(f.companion)==set(xx)
                assert len(f.extreme_points)==2*m
                assert all(f.extreme_points.count(x)==2 for x in xx)
                extrema+=len(f.extreme_points)
                for u in (0,f.maximum_step/7,f.maximum_step):
                    alt=f.at(u)
                    assert sum(alt.values())==1
                    assert all(proj(law,n)==proj(alt,n) for n in nn)
                if m>2:
                    edges+=geometry(yy,xx)
                maps+=1
    return maps,extrema,edges


def classification():
    rng=Random(20261220)
    harmonic=0
    for lam in (-1,F(1,2),2):
        normals=((1,0),(0,1),(1,1),(1,lam))
        for N in permutations(normals):
            assert four_cross_ratio(N) in {-1,F(1,2),2}
            harmonic+=1
    non=0
    for lam in tuple(F(i,j) for i in range(-7,14) for j in (1,4,7)):
        if lam in {-1,0,F(1,2),1,2}:
            continue
        normals=((1,0),(0,1),(1,1),(1,lam))
        assert four_cross_ratio(normals) not in {-1,F(1,2),2}
        U=list(dict.fromkeys((rng.randrange(-20,20),rng.randrange(-20,20))
                             for _ in range(10)))[:4]
        W=dict(zip(U,(F(1,10),F(2,10),F(3,10),F(4,10))))
        assert saturated_fibre(W,normals).maximum_step==0
        non+=1
    n4=((1,0),(0,1),(1,1),(1,-1))
    assert saturated_fibre({(0,0):F(1,2),(1,1):F(1,2)},n4).at(0)=={
        (0,0):F(1,2),(1,1):F(1,2)}
    p={(0,0):F(1,4),(1,1):F(1,4),(0,1):F(1,4),(1,0):F(1,4)}
    assert "collides" in saturated_fibre(p,n4).reason
    return harmonic,non


def multivariate():
    fits=0
    for d in range(3,10):
        basis1=tuple(F(i+1,i+2) for i in range(d))
        basis2=tuple(F(1-i,i+1) for i in range(d))
        base=tuple(F(i-7,i+1) for i in range(d))
        def linear(z):
            return tuple(z[0]*a+z[1]*b for a,b in zip(basis1,basis2))
        def point(z):
            return tuple(a+b for a,b in zip(base,linear(z)))
        for m in (2,3,4,6):
            Y,X,N=rational_interleaved(m,F(1,7))
            KK=tuple(linear(tangent(n)) for n in N)
            YY=tuple(point(v) for v in Y)
            LL={y:F(i+1,m*(m+1)//2) for i,y in enumerate(YY)}
            ff=saturated_line_fibre(LL,KK)
            assert ff.maximum_step==min(LL.values()) and set(ff.companion)==set(map(point,X))
            alt=ff.at(ff.maximum_step)
            for k in KK:
                a,b=defaultdict(F),defaultdict(F)
                for law,store in ((LL,a),(alt,b)):
                    for w,p in law.items():
                        store[quotient_line(w,k)]+=p
                assert a==b
            fits+=1
        # One reference atom moved out of the kernel plane.
        Y,_,N=rational_interleaved(4)
        YY=[point(v) for v in Y]
        YY[-1]=YY[-1][:-1]+(YY[-1][-1]+1,)
        key=saturated_line_fibre({y:F(1,4) for y in YY},
                                 tuple(linear(tangent(n)) for n in N))
        assert "outside one affine kernel plane" in key.reason
        fits+=1
    for d in range(3,9):
        K=tuple(tuple(int(i==j) for j in range(d)) for i in range(d))
        Y=[(0,)*d]+list(K[1:])
        law={v:F(1,d) for v in Y}
        assert "more than a plane" in saturated_line_fibre(law,K).reason
        # The first nonzero coordinate-axis ghosts are the parity cubes;
        # each has 2^(d-1)>d atoms at these dimensions.
        cube=(tuple(int(mask>>i&1) for i in range(d)) for mask in range(2**d))
        signed={x:(-1)**sum(x) for x in cube}
        assert sum(w>0 for w in signed.values())==2**(d-1)>d
        for k in K:
            weights=defaultdict(int)
            for x,w in signed.items():
                weights[quotient_line(x,k)]+=w
            assert not any(weights.values())
        fits+=1
    return fits


def pole():
    Y,X=harmonic_blowup_pair()
    N=((1,0),(0,1),(1,1),(1,-1))
    assert all(proj(Y,n)==proj(X,n) for n in N)
    FIB=saturated_fibre(Y,N)
    assert FIB.at(F(1,4))==X
    ds={y:min(max(map(abs,diff(y,x))) for x in X) for y in Y}
    assert set(ds.values())=={F(1,5)}
    nearest={y:min(X,key=lambda x:max(map(abs,diff(y,x)))) for y in Y}
    assert len(set(nearest.values()))==4
    match={dot(N[-1],x):x for x in X}
    assert max(abs(y[1]-match[dot(N[-1],y)][1]) for y in Y)==F(7,5)
    for j in range(1,27):
        eps=F(1,2**j)
        normal=(1,-1+eps)
        for y in Y:
            x=match[dot(N[-1],y)]
            assert abs(dot(normal,diff(y,x)))<=7*eps/5
        assert saturated_fibre(Y,N[:3]+(normal,)).maximum_step==0
    return 26


if __name__=="__main__":
    a=positive()
    b=classification()
    c=pole()
    d=multivariate()
    print("A122 PASS: rational affine pairs=%d, forced extrema=%d, edge tests=%d;"
          " harmonic reorderings=%d, nonharmonic controls=%d; pole perturbations=%d;"
          " ambient-space controls=%d" % (a+b+(c,d)))
