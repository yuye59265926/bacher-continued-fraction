"""Radial-side information for integer/near-integer slicing.

Exact rational hats, unit-circle balanced angular templates, and a
cube-kernel adversary for finite radial tables. The caller supplies
radial tables and exact probe weights. A point-shell toy exercises the
linear certificate only; the smooth log-band proof supplies small
projection errors, not arbitrary input shells.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import prod


def _pack(rows):
    out=defaultdict(F)
    for x,w in rows:
        w=F(w)
        if w<0:
            raise ValueError("negative mass")
        if w:
            out[x]+=w
    return tuple(sorted(out.items()))


def hats(start,end,K):
    """Balanced hats (center, halfwidth), support extends one width at edges."""
    start,end=F(start),F(end)
    if not isinstance(K,int) or K<2 or end<=start:
        raise ValueError("need K>=2 and increasing log window")
    H=max(F(1),(end-start)/(K-1))
    return tuple((start+j*H,H) for j in range(K))


def hat_value(s,center,H):
    s,center,H=map(F,(s,center,H))
    if H<=0:
        raise ValueError("hat width must be positive")
    return max(F(0),1-abs(s-center)/H)


def spherical_angle_pair(k,d=2):
    """Rational unit angular laws with mean zero and equal signed k-moments."""
    if not isinstance(k,int) or k<1 or not isinstance(d,int) or d<2:
        raise ValueError("need integer k>=1,d>=2")
    units=[]
    slopes=[]
    for j in range(k+2):
        s=F(j,4*(k+1))
        x,y=(1-s*s)/(1+s*s),2*s/(1+s*s)
        units.append((x,y)+(F(0),)*(d-2))
        slopes.append(y/x)
    b=[1/prod((t-u for m,u in enumerate(slopes) if m!=j),start=F(1))
       for j,t in enumerate(slopes)]
    a=[abs(g)/v[0]**k for g,v in zip(b,units)]
    A=[];B=[]
    if k%2:
        total=sum(a)
        for w,g,x in zip(a,b,units):
            v=x if g>0 else tuple(-t for t in x)
            A.append((v,w/total))
            B.append((tuple(-t for t in v),w/total))
    else:
        mass=sum(w for w,g in zip(a,b) if g>0)
        assert mass==sum(w for w,g in zip(a,b) if g<0)
        for w,g,v in zip(a,b,units):
            Z=A if g>0 else B
            Z.extend(((v,w/(2*mass)),(tuple(-t for t in v),w/(2*mass))))
    return _pack(A),_pack(B)


def with_common_angles(k,d=2):
    A,B=spherical_angle_pair(k,d)
    W=[]
    for v in ((F(0),F(1)),(F(3,5),F(-4,5))):
        v=v+(F(0),)*(d-2)
        W.extend(((v,F(1,8)),(tuple(-t for t in v),F(1,8))))
    return tuple(_pack([(v,w/2) for v,w in T]+W) for T in (A,B))


def null_vector(rows,n):
    """One nonzero rational zero vector for row action, or None."""
    A=[list(map(F,row)) for row in rows]
    if any(len(row)!=n for row in A):
        raise ValueError("inconsistent matrix dimension")
    piv=[]
    for j in range(n):
        u=next((i for i in range(len(piv),len(A)) if A[i][j]),None)
        if u is None:
            continue
        i=len(piv)
        A[u],A[i]=A[i],A[u]
        p=A[i][j]
        A[i]=[x/p for x in A[i]]
        for h in range(len(A)):
            if h!=i and A[h][j]:
                q=A[h][j]
                A[h]=[x-q*y for x,y in zip(A[h],A[i])]
        piv.append(j)
    j=next((q for q in range(n) if q not in piv),None)
    if j is None:
        return None
    x=[F(0)]*n
    x[j]=F(1)
    for i,q in enumerate(piv):
        x[q]=-A[i][j]
    return tuple(x)


def saturated_kernel(rows,n=None):
    """Find a cube-kernel point with at least n-rank(rows) saturated slots."""
    rows=[tuple(map(F,row)) for row in rows]
    if n is None:
        if not rows:
            raise ValueError("specify n for an empty matrix")
        n=len(rows[0])
    if n<0 or any(len(row)!=n for row in rows):
        raise ValueError("inconsistent matrix dimension")
    c=[F(0)]*n
    J=list(range(n))
    while J:
        v=null_vector([tuple(row[j] for j in J) for row in rows],len(J))
        if v is None:
            break
        t=min(((1 if s>0 else -1)-c[j])/s for j,s in zip(J,v) if s)
        assert t>0
        for j,s in zip(J,v):
            c[j]+=t*s
        J=[j for j in J if abs(c[j])<1]
    return tuple(c)


def _radial(table):
    out=_pack((F(r),F(w)) for r,w in table)
    if sum(w for r,w in out)!=1 or min(r for r,w in out)<0:
        raise ValueError("need unit positive radial probability law")
    return out


def finite_side_pair(k,radial_bands,weights,d=2):
    """Finite toy/certificate. Each weight probe is a callable of radius.

    Return two spatial laws, their common radial law, the shared angular
    tables for each probe, the matrix, and the saturated kernel point.
    Smooth separated radial blocks have to be supplied separately to
    inherit the small linear-projection error theorem.
    """
    R=tuple(_radial(T) for T in radial_bands)
    if not R:
        raise ValueError("at least one radial block required")
    V,W=with_common_angles(k,d)
    aV=dict(V);aW=dict(W)
    angles=sorted(set(aV)|set(aW))
    N=len(R)
    B=tuple(tuple(sum(F(f(r))*w for r,w in T if r) for T in R) for f in weights)
    c=saturated_kernel(B,N)
    radial=_pack((r,w/N) for T in R for r,w in T)
    A=[]
    C=[]
    for s,T in zip(c,R):
        for u in angles:
            v,w=aV.get(u,F(0)),aW.get(u,F(0))
            a=(v+w+s*(v-w))/2
            b=(v+w-s*(v-w))/2
            for r,m in T:
                x=tuple(r*x0 for x0 in u)
                A.append((x,m*a/N))
                C.append((x,m*b/N))
    # Signed angular tables allowed if requested weight has negative values.
    def signed_table(row):
        s=sum(row)/N
        return tuple((u,s*(aV.get(u,0)+aW.get(u,0))/2) for u in angles if s)
    return _pack(A),_pack(C),radial,tuple(map(signed_table,B)),B,c
