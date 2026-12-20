"""A144: exact rational first-order multicolor conditional DPP corrections.

Requires A143 dpp_color_inspect.py. Real symmetric kernels only, caller
certifies contraction, central tilt and the local-asymptotic hypothesis.
This code supplies leading coefficients, not numerical error bars.
"""
from fractions import Fraction as F
from itertools import product
from dpp_color_inspect import palm_pattern,color_stats


def _inv(S):
    n=len(S)
    A=[list(map(F,a))+[F(i==j) for j in range(n)] for i,a in enumerate(S)]
    for i in range(n):
        j=next((j for j in range(i,n) if A[j][i]),None)
        if j is None:
            raise ValueError("singular count covariance")
        A[i],A[j]=A[j],A[i]
        v=A[i][i]
        A[i]=[x/v for x in A[i]]
        for j in range(n):
            if j!=i and A[j][i]:
                v=A[j][i]
                A[j]=[x-v*y for x,y in zip(A[j],A[i])]
    return [row[n:] for row in A]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def _vec(A,x):
    return [dot(a,x) for a in A]


def _quad(A,x,y):
    return dot(x,_vec(A,y))


def _cubic(K,C,t):
    K=[tuple(map(F,row)) for row in K]
    a=[F(0) for row in K]
    for X,z in zip(C,t):
        for i in X:
            a[i]=F(z)
    active=[i for i,v in enumerate(a) if v]
    p=sum(a[i]**3*K[i][i] for i in active)
    q=sum(a[i]*a[j]**2*K[i][j]*K[j][i] for i in active for j in active)
    w=sum(a[i]*a[j]*a[h]*K[i][j]*K[j][h]*K[h][i]
          for i in active for j in active for h in active)
    return p-3*q+2*w


def cumulant_contraction(K,colors):
    """Return covariance inverse G and the vector v_i=sum_jl G_jl kappa_ijl."""
    C=tuple(tuple(X) for X in colors)
    u,V=color_stats(K,C)
    G=_inv(V)
    q=len(C)
    cache={}
    def cubic(ids):
        x=tuple(ids.count(i) for i in range(q))
        if x not in cache:
            cache[x]=_cubic(K,C,x)
        return cache[x]
    v=[]
    for i in range(q):
        v.append(sum(G[j][l]*(cubic((i,j,l))-cubic((i,j))-cubic((i,l))-cubic((j,l))
                     +cubic((i,))+cubic((j,))+cubic((l,)))/6
                     for j,l in product(range(q),repeat=2)))
    return tuple(map(tuple,G)),tuple(v)


def first_order_pattern(K,colors,target,pattern,contraction=None):
    """Return Palm probability and additive correction to its Bayes ratio."""
    C=tuple(tuple(X) for X in colors)
    u,V=color_stats(K,C)
    z=tuple(map(F,target))
    if len(z)!=len(u):
        raise ValueError("target dimension differs")
    B,P,_=palm_pattern(K,pattern)
    m,W=color_stats(B,C)
    G,v=contraction if contraction is not None else cumulant_contraction(K,C)
    h=[x-y for x,y in zip(m,u)]
    t=[x-y+w/2 for x,y,w in zip(z,u,v)]
    penalty=sum(G[i][j]*(W[i][j]-V[i][j]) for i,j in product(range(len(u)),repeat=2))
    out=_quad(G,h,t)-(_quad(G,h,h)+penalty)/2
    return P,out


def zero_edge_correction(K,colors,i,j):
    """At K[i,j]=0, leading conditional covariance and decomposed terms.

    Result is (covariance_leading, off_diagonal_response, diagonal_inner).
    Computes full quota inverse covariance (all colors listed).
    """
    K=tuple(tuple(map(F,row)) for row in K)
    C=tuple(frozenset(A) for A in colors)
    if i==j or K[i][j]!=0:
        raise ValueError("two distinct items with zero original cross-kernel required")
    G=_inv(color_stats(K,C)[1])
    a=[(K[i][i] if i in X else F(0))-sum(K[i][v]*K[v][i] for v in X) for X in C]
    b=[(K[j][j] if j in X else F(0))-sum(K[j][v]*K[v][j] for v in X) for X in C]
    u=[-sum(K[i][v]*K[v][j] for v in X) for X in C]
    p,q=_quad(G,u,u),_quad(G,a,b)
    return p-q,p,q
