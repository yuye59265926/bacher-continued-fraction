"""Exact rational balanced-minor budgets for a Slater graph chart.

T is a real matrix from occupied modal columns to empty modal rows.
Each row/column is labeled by its group. The actual graph matrix is
sqrt(scale_square)*T with T, scale_square rational and scale_square>0.
This tool does not construct a spectral chart from an arbitrary kernel.
Dependencies: Python standard library. Full charge_budget enumerates minors.
"""
from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations

def determinant(A):
    """Fraction determinant, including the empty determinant."""
    A=[list(map(F,row)) for row in A]
    n=len(A); ans=F(1)
    if any(len(row)!=n for row in A):raise ValueError("expected a square matrix")
    for j in range(n):
        i=next((k for k in range(j,n) if A[k][j]),None)
        if i is None:return F(0)
        if i!=j:A[i],A[j]=A[j],A[i];ans=-ans
        p=A[j][j];ans*=p
        for k in range(j+1,n):
            x=A[k][j]/p
            if x:
                for h in range(j+1,n):A[k][h]-=x*A[j][h]
    return ans

def _inverse(A):
    n=len(A); M=[list(map(F,A[i]))+[F(i==j) for j in range(n)] for i in range(n)]
    for j in range(n):
        i=next(i for i in range(j,n) if M[i][j])
        M[i],M[j]=M[j],M[i]
        x=M[j][j];M[j]=[a/x for a in M[j]]
        for i in range(n):
            if i!=j:
                x=M[i][j]
                if x:M[i]=[a-x*b for a,b in zip(M[i],M[j])]
    return tuple(tuple(row[n:]) for row in M)

def _validate(T, row_groups, col_groups):
    rg,cg=tuple(row_groups),tuple(col_groups)
    T=tuple(tuple(map(F,row)) for row in T)
    if len(T)!=len(rg) or any(len(row)!=len(cg) for row in T):
        raise ValueError("matrix dimensions and groups disagree")
    return T,rg,cg

def _girth(T,rg,cg):
    adj={g:set() for g in rg+cg}
    for i,row in enumerate(T):
        for j,x in enumerate(row):
            if x:adj[cg[j]].add(rg[i])
    best=None
    for root in adj:
        dist={root:0}; todo=deque([root])
        while todo:
            u=todo.popleft();d=dist[u]+1
            if best is not None and d>=best:continue
            for v in adj[u]:
                if v==root:
                    best=d;break
                if v not in dist:
                    dist[v]=d;todo.append(v)
    return best

def transfer_girth(T,row_groups,col_groups):
    """Length of shortest directed transfer cycle; None if acyclic.
    A nonzero within-group entry is a loop of length 1.
    """
    return _girth(*_validate(T,row_groups,col_groups))

def charge_budget(T,row_groups,col_groups,scale_square=1):
    """Audit graph norm, spectral-rounding condition, sector mass, and TV^2 upper bound.
    Target charge vector is the one of the occupied base. Fractions throughout.
    """
    T,rg,cg=_validate(T,row_groups,col_groups)
    s=F(scale_square)
    if s<=0:raise ValueError("scale_square must be positive")
    n=len(cg);r=len(rg)
    C=[[F(i==j)+s*sum(T[k][i]*T[k][j] for k in range(r))
        for j in range(n)] for i in range(n)]
    Z=determinant(C); D=_inverse(C)
    l=s*sum(x*x for row in T for x in row)
    diag=s*sum(T[i][j]**2 for i in range(r) for j in range(n) if rg[i]==cg[j])
    rounding_chart=(l<1 and not any(sum(T[i][h]*D[h][j] for h in range(n))
                    for i in range(r) for j in range(n) if rg[i]==cg[j]))
    bal=[F(1)]
    for k in range(1,min(n,r)+1):
        col={}
        for J in combinations(range(n),k):
            sig=frozenset(Counter(cg[j] for j in J).items())
            col.setdefault(sig,[]).append(J)
        c=F(0)
        for I in combinations(range(r),k):
            sig=frozenset(Counter(rg[i] for i in I).items())
            c+=sum(determinant([[T[i][j] for j in J] for i in I])**2
                   for J in col.get(sig,()))
        bal.append(s**k*c)
    mass=sum(bal)/Z
    return dict(chart_norm_square=l,diag_weight=diag,total_normalizer=Z,
                sector_mass=mass,leak=1-mass,balanced_by_order=tuple(bal),
                tv_bound_square=1-1/sum(bal),girth=_girth(T,rg,cg),
                spectral_rounding_chart=rounding_chart)
