"""A122: exact one-sided saturated planar projection fibres.

There are m>=2 pairwise distinct line projections with rational normals,
and the reference law has <=m atoms. This tool returns either the singleton
reference law or a complete one-parameter family of matching laws, with
no cap on the competitor. Standard library and Fraction only.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def vec(x):
    t=tuple(map(F,x))
    if len(t)!=2:
        raise ValueError("planar vectors required")
    return t


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]


def det(a,b):
    return a[0]*b[1]-a[1]*b[0]


def diff(a,b):
    return a[0]-b[0],a[1]-b[1]


def _normals(normals):
    N=tuple(map(vec,normals))
    if len(N)<2 or any(not det(u,v) for i,u in enumerate(N) for v in N[i+1:]):
        raise ValueError("at least two pairwise nonparallel nonzero normals required")
    return N


def tangent(n):
    return -n[1],n[0]


@dataclass(frozen=True)
class Fibre:
    reference: dict
    companion: tuple
    maximum_step: F
    reason: str
    extreme_points: tuple = ()

    def at(self,t):
        """All matching laws are obtained by a step in [0,maximum_step]."""
        t=F(t)
        if not 0<=t<=self.maximum_step:
            raise ValueError("step outside exact fibre")
        if not t:
            return dict(self.reference)
        return {**{v:a-t for v,a in self.reference.items() if a>t},
                **{v:t for v in self.companion}}


def _extreme(y,base,n,alln):
    a=tangent(n)
    norm=dot(n,n)
    Y=tuple(diff(v,base) for v in y if v!=base)
    bs=tuple(dot(v,n)/norm for v in Y)
    assert all(z>0 for z in bs) or all(z<0 for z in bs)
    Ss=sum(dot(u,a)/dot(u,n) for d in alln if d!=n for u in (tangent(d),))
    t=(sum(dot(v,a)/(norm*b) for v,b in zip(Y,bs))-Ss)/sum(1/b for b in bs)
    out=tuple(x+t*v for x,v in zip(base,a))
    assert dot(out,n)==dot(base,n)
    return out


def saturated_fibre(reference,normals):
    """Exact saturated reference fibre for m pairwise nonparallel directions."""
    N=_normals(normals)
    m=len(N)
    nu={vec(v):F(p) for v,p in reference.items() if p}
    if not nu or len(nu)>m or min(nu.values())<=0 or sum(nu.values())!=1:
        raise ValueError("normalized reference with support <= number of maps required")
    Y=tuple(nu)
    if len(Y)<m:
        return Fibre(nu,(),F(0),"strictly fewer reference atoms than directions")
    for n in N:
        if len({dot(n,v) for v in Y})!=m:
            return Fibre(nu,(),F(0),"the reference collides in a measured projection")
    extremes=[]
    for n in N:
        for y in (min(Y,key=lambda x:dot(n,x)),max(Y,key=lambda x:dot(n,x))):
            extremes.append(_extreme(Y,y,n,N))
    X=tuple(sorted(set(extremes)))
    if len(X)!=m or set(X).intersection(Y):
        return Fibre(nu,(),F(0),"forced extreme companion has wrong size or overlap",
                     tuple(extremes))
    if any(sorted(dot(n,v) for v in X)!=sorted(dot(n,v) for v in Y) for n in N):
        return Fibre(nu,(),F(0),"forced extreme companion does not match projections",
                     tuple(extremes))
    return Fibre(nu,X,min(nu.values()),"complete one-parameter fibre",tuple(extremes))


def four_cross_ratio(normals):
    """A cross-ratio of four labelled lines; harmonic iff in {-1,1/2,2}."""
    N=_normals(normals)
    if len(N)!=4:
        raise ValueError("exactly four normals required")
    a,b,c,d=N
    return det(a,c)*det(b,d)/(det(a,d)*det(b,c))


def rational_interleaved(m,t=F(1,9)):
    """Exact interleaved regular pairs after an affine change, m=2,3,4,6."""
    if m not in (2,3,4,6):
        raise ValueError("examples implemented only for m=2,3,4,6")
    t=F(t)
    if not 0<t<F(1,4):
        raise ValueError("choose 0<t<1/4 to preserve interleaving")
    d=1 if m in (2,4) else 3
    pair={2:(-1,0),3:(F(-1,2),F(1,2)),4:(0,1),6:(F(1,2),F(1,2))}
    c,s=map(F,pair[m])
    def rotate(x,a,b):
        u,v=x
        return a*u-d*b*v,b*u+a*v
    Y=[(F(1),F(0))]
    for i in range(1,m):
        Y.append(rotate(Y[-1],c,s))
    assert rotate(Y[-1],c,s)==Y[0]
    C=(1-d*t*t)/(1+d*t*t)
    S=2*t/(1+d*t*t)
    X=[rotate(v,C,S) for v in Y]
    B=[v for x,y in zip(X,Y) for v in (y,x)]
    N=tuple(tangent(diff(B[j+1],B[j])) for j in range(m))
    assert _normals(N)==N
    return tuple(Y),tuple(X),N


def harmonic_blowup_pair():
    """Uniform four-atom pair with W_p=1/5 in max norm, used in the note."""
    u,v=F(4,5),F(3,5)
    Y=((u,v),(-v,u),(-u,-v),(v,-u))
    X=tuple((x,-y) for x,y in Y)
    return {v:F(1,4) for v in Y},{v:F(1,4) for v in X}


def _rank(rows):
    A=[list(map(F,r)) for r in rows]
    h=0
    for j in range(len(A[0]) if A else 0):
        i=next((i for i in range(h,len(A)) if A[i][j]),None)
        if i is None:
            continue
        A[i],A[h]=A[h],A[i]
        for i in range(h+1,len(A)):
            if A[i][j]:
                c=A[i][j]/A[h][j]
                A[i]=[x-c*y for x,y in zip(A[i],A[h])]
        h+=1
        if h==len(A):
            break
    return h


def quotient_line(x,kernel):
    """An explicit rational representative of x modulo the given line."""
    x,u=tuple(map(F,x)),tuple(map(F,kernel))
    j=next((j for j,v in enumerate(u) if v),None)
    if j is None or len(x)!=len(u):
        raise ValueError("compatible point and nonzero line required")
    return tuple(v-x[j]*u[i]/u[j] for i,v in enumerate(x) if i!=j)


def saturated_line_fibre(reference,kernels):
    """Complete saturated fibre for maps with one-dimensional kernels.

    Works in any finite ambient dimension >=2, with rational input. The
    kernels are nonzero pairwise nonparallel vectors. No restriction on
    the competitor's support. Planar rational input may also use normals.
    """
    K=tuple(tuple(map(F,u)) for u in kernels)
    nu={tuple(map(F,v)):F(w) for v,w in reference.items() if w}
    m=len(K)
    if (m<2 or not nu or len(nu)>m or min(nu.values())<=0 or sum(nu.values())!=1
        or len(set(map(len,tuple(nu)+K)))!=1 or len(K[0])<2
        or any(_rank((u,v))!=2 for i,u in enumerate(K) for v in K[i+1:])):
        raise ValueError("normalized reference and distinct nonparallel lines required")
    if len(nu)<m:
        return Fibre(nu,(),F(0),"strictly fewer reference atoms than directions")
    if _rank(K)>2:
        return Fibre(nu,(),F(0),"the kernel directions span more than a plane")
    u,v=K[:2]
    d=len(u)
    i,j=next((i,j) for i in range(d) for j in range(i+1,d)
             if u[i]*v[j]!=u[j]*v[i])
    divisor=u[i]*v[j]-u[j]*v[i]
    def coeff(x):
        return ((x[i]*v[j]-x[j]*v[i])/divisor,
                (u[i]*x[j]-u[j]*x[i])/divisor)
    def lin(z):
        a,b=z
        return tuple(a*ui+b*vi for ui,vi in zip(u,v))
    base=next(iter(nu))
    planar={}
    for x,p in nu.items():
        r=tuple(a-b for a,b in zip(x,base))
        y=coeff(r)
        if lin(y)!=r:
            return Fibre(nu,(),F(0),"reference is outside one affine kernel plane")
        planar[y]=p
    out=saturated_fibre(planar,tuple(tangent(coeff(w)) for w in K))
    def lift(z):
        return tuple(a+b for a,b in zip(base,lin(z)))
    return Fibre(nu,tuple(lift(y) for y in out.companion),
                 out.maximum_step,out.reason,tuple(lift(y) for y in out.extreme_points))
