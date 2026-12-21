"""A304: 4/6-cycle frame and dense bipartite matching curvature certificate.
Positive entries give edge weights; zeros are absent. Standard library.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod


def data(W):
    W=[tuple(map(F,row)) for row in W]; n=len(W)
    if n<3 or any(len(row)!=n for row in W) or any(x<0 for row in W for x in row):
        raise ValueError("need nonnegative square weight matrix, n >= 3")
    N=[{j for j,v in enumerate(row) if v>0} for row in W]
    D=[sum(j in row for row in N) for j in range(n)]
    return W,N,D


def _solve(A,b):
    try:
        mat=[list(map(F,r))+[F(c)] for r,c in zip(A,b)]
        n=len(mat)
        for j in range(n):
            i=next(i for i in range(j,n) if mat[i][j])
            mat[i],mat[j]=mat[j],mat[i]
            c=mat[j][j]
            for k in range(j,n+1):
                mat[j][k]/=c
            for i in range(n):
                if i!=j and mat[i][j]:
                    w=mat[i][j]
                    for k in range(j,n+1):
                        mat[i][k]-=w*mat[j][k]
        return tuple(r[-1] for r in mat)
    except StopIteration as exc:
        raise ValueError("support must be connected") from exc


def _probe(H,n):
    H=tuple(tuple(map(F,row)) for row in H)
    if len(H)!=n or any(len(row)!=n for row in H):
        raise ValueError("probe dimension mismatch")
    return H


def center_probe(W,H):
    """Orthogonal projection to row/column-zero support directions."""
    W,N,D=data(W); n=len(W)
    H=_probe(H,n)
    A=[[0]*(2*n-1) for _ in range(2*n-1)]
    u=[F(0)]*(2*n-1)
    for i,js in enumerate(N):
        A[i][i]=len(js)
        for j in js:
            u[i]+=H[i][j]
            if j<n-1:
                A[i][n+j]=A[n+j][i]=1
                u[n+j]+=H[i][j]
    for j in range(n-1):
        A[n+j][n+j]=D[j]
    v=_solve(A,u)+(F(0),)
    return tuple(tuple(H[i][j]-v[i]-v[n+j] if j in N[i] else F(0)
                       for j in range(n)) for i in range(n))


def short_cycle_ratio(W):
    """Exact maximal alternating weight ratio of supported simple 4/6-cycles.
    Direct bounded-size audit, O(n^6); not used by the fast frame routine.
    """
    W,N,D=data(W); n=len(W)
    worst=[F(1),F(1)]
    for k in (2,3):
        for r in combinations(range(n),k):
            for c in combinations(range(n),k):
                P=[(p,prod(W[i][j] for i,j in zip(r,p)))
                   for p in permutations(c) if all(j in N[i] for i,j in zip(r,p))]
                for (a,x),(b,y) in combinations(P,2):
                    if all(i!=j for i,j in zip(a,b)):
                        worst[k-2]=max(worst[k-2],x/y,y/x)
    return tuple(worst)


def frame(W,H):
    """Exact Q4 and Q6, row triangle defects, and guaranteed frame bound.
    H is assumed already centered for interpreting the frame certificate.
    Needs every pair of rows to have a common neighbor.
    """
    W,N,D=data(W); n=len(W)
    H=_probe(H,n)
    if (any(sum(H[i][j] for j in N[i]) for i in range(n)) or
        any(sum(H[i][j] for i in range(n) if j in N[i]) for j in range(n)) or
        any(H[i][j] for i in range(n) for j in range(n) if j not in N[i])):
        raise ValueError("center the probe on the support")
    stat={};Q4=F(0);degenerate=F(0)
    for i,j in combinations(range(n),2):
        C=sorted(N[i]&N[j]); z=[H[i][k]-H[j][k] for k in C]
        c=len(z)
        if not c:
            raise ValueError("empty common-neighbor pair")
        s=sum(z);t=sum(x*x for x in z)
        stat[i,j]=(c,s,t); stat[j,i]=(c,-s,t)
        Q4+=c*t-s*s
        degenerate+=sum((D[k]-2)*(c*x*x-2*x*s+t) for k,x in zip(C,z))
    Q6with=F(0); S=F(0)
    for i,j,k in combinations(range(n),3):
        a,u,u2=stat[i,j];b,v,v2=stat[j,k];c,w,w2=stat[k,i]
        Q6with+=b*c*u2+a*c*v2+a*b*w2+2*c*u*v+2*a*v*w+2*b*w*u
        S+=(u/a+v/b+w/c)**2
    Q6=Q6with-degenerate
    nc=min(len(N[i]&N[j]) for i,j in combinations(range(n),2))
    md=min(D)
    return {"q4":Q4,"q6":Q6,"degenerate":degenerate,"triangles":S,
            "gamma":nc,"min_column_degree":md,"norm2":sum(x*x for row in H for x in row),
            "frame_upper":Q4/F(md*nc)+(Q6+2*n*Q4)/F(md*nc**3)}


def variance_bound(W,H,K=None):
    """Lower bound for dense case. If K supplied, caller certifies ratio <= K."""
    W,N,D=data(W);n=len(W)
    delta=min(min(map(len,N)),min(D))
    Gap=2*delta-n
    if Gap<5:
        raise ValueError("certificate needs 2*minimum_degree-n >= 5")
    K=max(short_cycle_ratio(W)) if K is None else F(K)
    if K<1:
        raise ValueError("alternating ratio bound must be >= 1")
    c=F(Gap-4)/(2*K*n)
    kappa=F(Gap,n)
    info=frame(W,H)
    four=c*c*info["q4"]/(4*K*n**3)
    six=c**3*info["q6"]/(36*K*K*n**5)
    uniform=kappa**3*c**3/(432*K*K*n)
    pmax=K/(K+Gap-1)
    return {"uniform":uniform, "four":four,"six":six,
            "directional":max(four,six), "ratio":K,"gap":Gap,
            "edge_probability_upper":pmax, "normalized_uniform":uniform/pmax}
