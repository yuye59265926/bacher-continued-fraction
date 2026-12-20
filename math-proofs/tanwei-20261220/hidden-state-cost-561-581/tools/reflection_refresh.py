"""Reflection symmetrization of second-order HMM refresh certificates.

D[j][a][b] is the chronological stationary joint triple table with positive
effective pair masses and D[j][a][b]==D[b][a][j]. A83 pair_refresh_socp.py
validates rational unrestricted floors. This module converts exactly between
those floors and symmetric entrywise shifted-moment certificates.
compile_reversible supports supplied rational weighted CP terms, or a
diagonally-dominant automatic factorization. It is not a general CP solver.
JSON CLI: {"D":...,"t":...,"u":...} or {"D":...,"t":...,"L":...}.
Add "compile":true for the ordinary reversible compiler.
"""
from fractions import Fraction as F
import json
import sys
from pair_refresh_socp import cone_data, check


def _f(x):
    if isinstance(x,float):raise TypeError("use exact rationals")
    return F(x)


def _prepare(D):
    C=cone_data(D)
    p,mu=C["p"],C["mu"];m=len(p)
    D=[[[_f(x) for x in r] for r in s] for s in D]
    if any(D[j][a][b]!=D[b][a][j]
           for a in range(m) for j in range(m) for b in range(m)):
        raise ValueError("chronological triple table is not reflection-symmetric")
    S=[[[D[j][a][b]/p[a]-mu[a][j]*mu[a][b] for b in range(m)]
        for j in range(m)] for a in range(m)]
    return m,p,mu,S


def symmetric_data(D):
    """For z normalized slack, require 0<=z<=1 and:
    z[a,j]z[a,b] >= each returned c (including negative covariance diagonals);
    (1-z[a,b])(1-z[b,a]) >= tau**2/B[a,b].
    Maximizing tau is a single SOCP; these are rational coefficients.
    """
    m,p,mu,S=_prepare(D)
    return dict(B=[[mu[a][b]/p[b] for b in range(m)] for a in range(m)],
                c=[(a,j,b,-S[a][j][b]/(mu[a][j]*mu[a][b]))
                   for a in range(m) for j in range(m) for b in range(j,m)
                   if S[a][j][b]<0])


def _shift(data,t,L):
    m,p,mu,S=data
    t=_f(t)
    if not 0<=t<1 or len(L)!=m or any(len(r)!=m for r in L):
        raise ValueError("invalid t or coordinate floor matrix")
    L=[[_f(v) for v in r] for r in L]
    if any(not 0<=L[a][b]<=mu[a][b] for a in range(m) for b in range(m)):
        raise ValueError("coordinate out of range")
    if any(L[a][b]*L[b][a]<t*p[a]*mu[a][b] for a in range(m) for b in range(m)):
        raise ValueError("a mirrored floor product is too small")
    d=[[mu[a][b]-L[a][b] for b in range(m)] for a in range(m)]
    G=[[[S[a][j][b]+d[a][j]*d[a][b] for b in range(m)] for j in range(m)]
       for a in range(m)]
    if any(v<0 for A in G for r in A for v in r):
        raise ValueError("negative shifted-moment entry")
    return t,L,d,G


def repair(D,t,u):
    """Unrestricted A83 floors -> reflection-symmetric coordinate floors."""
    data=_prepare(D);m,p,mu,S=data
    check(D,t,u);t=_f(t)
    if not t:
        L=[[F(0)]*m for _ in range(m)]
        return dict(L=L,shifted=_shift(data,t,L)[3])
    x=[[_f(u[a][b])/p[b] for b in range(m)] for a in range(m)]
    theta=[[q/(t+q) for q in row] for row in x]
    delta=[[1-(t+x[a][b])*p[b]/mu[a][b] for b in range(m)] for a in range(m)]
    L=[[mu[a][b]*(1-(delta[a][b]+theta[b][a])/2) for b in range(m)]
       for a in range(m)]
    return dict(L=L,shifted=_shift(data,t,L)[3])


def to_unrestricted(D,t,L):
    """Entrywise shifted moments -> A83 rational floors."""
    data=_prepare(D);m,p,mu,S=data
    t,L,d,G=_shift(data,t,L)
    u=[[F(0)]*m for _ in range(m)]
    if t:
        for a in range(m):
            for b in range(m):
                # Outgoing negative deviation from history (a,b).
                if any(v<0 for v in S[b][a]):
                    u[a][b]=t*p[b]*d[b][a]/L[b][a]
    check(D,t,u)
    return u


def _dd(G):
    m=len(G);terms=[]
    for j in range(m):
        c=G[j][j]-sum(G[j][k] for k in range(m) if j!=k)
        if c<0:raise ValueError("not diagonally dominant; supply CP terms")
        if c:terms.append((c,[int(i==j) for i in range(m)]))
        for k in range(j):
            c=G[j][k]
            if c:terms.append((c,[int(i in (j,k)) for i in range(m)]))
    return terms


def compile_reversible(D,t,L,terms=None):
    """Each optional terms[a] is [(nonnegative coefficient, z>=0),...],
    expressing shifted[a] as sum(c*z*z^T). Realizes a reversible P.
    """
    data=_prepare(D);m,p,mu,S=data
    t,L,d,G=_shift(data,t,L)
    if terms is None:terms=[_dd(A) for A in G]
    if len(terms)!=m:raise ValueError("one CP factor list per label")
    R=[];pi=[];labels=[]
    for a in range(m):
        C=[[F(0)]*m for _ in range(m)]
        scale=sum(d[a])
        for c,z in terms[a]:
            c=_f(c);z=list(map(_f,z))
            if c<0 or len(z)!=m or min(z)<0:raise ValueError("bad CP term")
            Z=sum(z)
            if not c or not Z:continue
            if not scale:raise ValueError("nonzero CP term with zero slack")
            for j in range(m):
                for b in range(m):C[j][b]+=c*z[j]*z[b]
            R.append([l+scale*v/Z for l,v in zip(L[a],z)])
            pi.append(p[a]*c*Z*Z/(scale*scale));labels.append(a)
        if C!=G[a]:raise ValueError("CP terms do not recover shifted moment")
        if not scale:
            R.append(mu[a]);pi.append(p[a]);labels.append(a)
    P=[[pi[j]*R[i][b]*R[j][a]/(p[a]*mu[a][b])
        for j,b in enumerate(labels)] for i,a in enumerate(labels)]
    return dict(P=P,pi=pi,labels=labels,predictors=R)


def _cli():
    obj=json.load(sys.stdin)
    D,t=obj["D"],obj["t"]
    if "u" in obj:out=repair(D,t,obj["u"])
    else:out={"L":obj["L"],"u":to_unrestricted(D,t,obj["L"])}
    if obj.get("compile"):out["model"]=compile_reversible(D,t,out["L"],obj.get("terms"))
    print(json.dumps(out,default=str))


if __name__=="__main__":
    _cli()
