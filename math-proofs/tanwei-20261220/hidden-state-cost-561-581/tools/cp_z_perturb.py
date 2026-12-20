"""Construct exact rational CP factors after a PSD Z-matrix addition.

Input terms=(nonnegative weight, nonnegative vector), representing C.
For symmetric PSD Z-matrix M, entrywise nonnegative C+M is factored by
scaling M to a graph Laplacian plus diagonal, then splitting coordinates.
Python standard library. Optional explicit scaling is checked.
JSON stdin: {"terms":[[weight,[...]],...],"M":[[...]],"compress":true}.
All rationals may be integers or strings.
"""
from fractions import Fraction as F
import json
import sys


def _f(x):
    if isinstance(x,float):raise TypeError("use exact rationals")
    return F(x)


def _matrix(M):
    n=len(M)
    if not n or any(len(r)!=n for r in M):raise ValueError("expected square matrix")
    return [list(map(_f,row)) for row in M]


def _rref(A,N):
    """Row reduce across N pivot columns; preserve any augmented columns."""
    V=[list(map(F,row)) for row in A];p=[]
    for j in range(N):
        k=next((k for k in range(len(p),len(V)) if V[k][j]),None)
        if k is None:continue
        i=len(p);V[i],V[k]=V[k],V[i]
        c=V[i][j];V[i]=[x/c for x in V[i]]
        for k in range(len(V)):
            if k!=i and V[k][j]:
                d=V[k][j];V[k]=[x-d*y for x,y in zip(V[k],V[i])]
        p.append(j)
        if len(p)==len(V):break
    return V,p


def _kernel(R,p,n):
    f=next(j for j in range(n) if j not in p)
    y=[F(0)]*n;y[f]=F(1)
    for i,j in enumerate(p):y[j]=-R[i][f]
    return y


def positive_scaling(M,scaling=None):
    """Find r>0 with Mr>=0, or refuse. For a symmetric Z-matrix equivalent to PSD."""
    M=_matrix(M);n=len(M)
    if any(M[i][j]!=M[j][i] or (i!=j and M[i][j]>0)
           for i in range(n) for j in range(n)):
        raise ValueError("need symmetric Z-matrix")
    if scaling is not None:
        r=list(map(_f,scaling))
    else:
        seen=set();r=[F(0)]*n
        for v in range(n):
            if v in seen:continue
            seen.add(v);C=[v]
            for i in C:
                for j in range(n):
                    if i!=j and M[i][j]<0 and j not in seen:
                        C.append(j);seen.add(j)
            k=len(C)
            R,p=_rref([[M[i][j] for j in C]+[F(1)] for i in C],k)
            u=[R[i][-1] for i in range(k)] if len(p)==k else [
                abs(w) for w in _kernel(R,p,k)]
            for i,z in zip(C,u):r[i]=z
    if len(r)!=n or min(r)<=0 or any(sum(x*y for x,y in zip(row,r))<0 for row in M):
        raise ValueError("no positive PSD Z-matrix scaling")
    return r


def _terms(terms,n):
    C=[]
    for c,v in terms:
        c=_f(c);v=tuple(map(_f,v))
        if c<0 or len(v)!=n or min(v)<0:raise ValueError("invalid CP term")
        if c and any(v):C.append((c,v))
    return C


def gram(terms,n):
    T=_terms(terms,n)
    return [[sum((c*v[i]*v[j] for c,v in T),F(0)) for j in range(n)]
            for i in range(n)]


def compress_terms(T,n):
    """Rational conic Carathéodory reduction, at most n(n+1)/2 terms."""
    T=_terms(T,n)
    while len(T)>n*(n+1)//2:
        R,I=_rref([[v[i]*v[j] for c,v in T] for i in range(n) for j in range(i,n)],len(T))
        y=_kernel(R,I,len(T))
        h=min(c/a for (c,v),a in zip(T,y) if a>0)
        T=[(c-h*a,v) for (c,v),a in zip(T,y) if c-h*a]
    return T


def _split(T,i,j,w):
    A=[]
    for c,v in T:
        cap=c*v[i]*v[j]
        if not w or not cap:
            A.append((c,v));continue
        q=min(w,cap);w-=q
        lam=q/cap;s=v[i]+v[j]
        if lam<1:A.append((c*(1-lam),v))
        y=list(v);y[i]=s;y[j]=F(0)
        z=list(v);z[i]=F(0);z[j]=s
        A.append((c*lam*v[i]/s,tuple(y)))
        A.append((c*lam*v[j]/s,tuple(z)))
    if w:raise ValueError("not enough off-diagonal moment for this edge")
    return A


def perturb(terms,M,scaling=None,compress=True):
    """Return weighted rational CP terms for C+M or reject invalid domain."""
    M=_matrix(M);n=len(M);T=_terms(terms,n)
    r=positive_scaling(M,scaling)
    C=gram(T,n)
    if any(C[i][j]+M[i][j]<0 for i in range(n) for j in range(n)):
        raise ValueError("C+M has a negative entry")
    T=[(c,tuple(v[i]*r[i] for i in range(n))) for c,v in T]
    if compress:T=compress_terms(T,n)
    for i in range(n):
        for j in range(i):
            w=-r[i]*M[i][j]*r[j]
            if w:
                T=_split(T,i,j,w)
                if compress:T=compress_terms(T,n)
    for i in range(n):
        w=r[i]*sum(M[i][j]*r[j] for j in range(n))
        if w:T.append((w,tuple(F(i==j) for j in range(n))))
    if compress:T=compress_terms(T,n)
    return [(c,tuple(v[i]/r[i] for i in range(n))) for c,v in T]


def _cli():
    x=json.load(sys.stdin)
    T=perturb(x["terms"],x["M"],x.get("scaling"),x.get("compress",True))
    print(json.dumps({"terms":T},default=str))


if __name__=="__main__":
    _cli()
