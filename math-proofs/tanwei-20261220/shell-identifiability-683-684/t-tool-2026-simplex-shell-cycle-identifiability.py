"""A207: rational atoms and cumulative cutoffs for coordinate-simplex shells.

Coefficients a[i][j]>=0 and one positive matching required. The plan uses
exhaustive permutations (small n), exact max-product closure and calibrated
axes. Each physical t_i is nonnegative. This does not solve general
polyhedral shell intersection.
"""
from fractions import Fraction as F
from itertools import permutations,product
from math import factorial
from collections import defaultdict


def prod(values):
    out=F(1)
    for v in values:
        out*=v
    return out


def closure(matrix):
    n=len(matrix)
    C=[list(map(F,row)) for row in matrix]
    for i in range(n):
        C[i][i]=max(C[i][i],F(1))
    for k in range(n):
        for i in range(n):
            for j in range(n):
                C[i][j]=max(C[i][j],C[i][k]*C[k][j])
    if any(C[i][i]!=1 for i in range(n)):
        raise ValueError("positive-gain cycle")
    return tuple(map(tuple,C))


def normalize(a):
    a=tuple(tuple(map(F,row)) for row in a)
    n=len(a)
    if not n or any(len(row)!=n or min(row)<0 for row in a):
        raise ValueError("nonempty square nonnegative array required")
    weight=F(-1)
    count=0
    for P in permutations(range(n)):
        candidate=prod(a[i][P[i]] for i in range(n))
        if candidate>weight:
            perm=P
            weight=candidate
            count=1
        elif candidate==weight:
            count+=1
    if not weight:
        raise ValueError("zero matching: true mixed measure is zero")
    W=tuple(tuple(a[i][j] for j in perm) for i in range(n))
    U=tuple(tuple(w/W[i][i] for w in row) for i,row in enumerate(W))
    D=tuple(max(row) for row in closure(U))
    K=tuple(1/(W[i][i]*D[i]) for i in range(n))
    B=tuple(tuple(K[i]*W[i][j]*D[j] for j in range(n)) for i in range(n))
    C=closure(B)
    remaining=set(range(n))
    groups=[]
    while remaining:
        i=min(remaining)
        group=tuple(j for j in sorted(remaining) if C[i][j]==C[j][i]==1)
        remaining.difference_update(group)
        groups.append(group)
    return dict(perm=perm,scale=D,mult=K,matrix=B,paths=C,
                blocks=tuple(groups),mass=weight/factorial(n),optimal_count=count)


def threshold_atom(plan,thresholds,certificate=False):
    """Physical point, physical mass; optional actual normalized slope segments."""
    P=plan['perm']
    n=len(P)
    t=tuple(map(F,thresholds))
    if len(t)!=n or min(t)<0:
        raise ValueError("one nonnegative threshold per color")
    D,K,B,C=(plan[k] for k in ('scale','mult','matrix','paths'))
    u=tuple(k*r for k,r in zip(K,t))
    z=tuple(max(c*r for c,r in zip(row,u)) for row in C)
    x=[F(0)]*n
    for i,j in enumerate(P):
        x[j]=D[i]*z[i]
    if not certificate:
        return tuple(x),plan['mass']
    dist=[0 if z[i]==u[i] else n+1 for i in range(n)]
    for _ in range(n):
        for i in range(n):
            for j in range(n):
                if B[i][j]>0 and z[i]==B[i][j]*z[j] and dist[j]+1<dist[i]:
                    dist[i]=dist[j]+1
    if max(dist)>=n:
        raise AssertionError("shortest active path not found")
    parent=tuple(None if not dist[i] else next(
        j for j in range(n) if B[i][j]>0 and z[i]==B[i][j]*z[j] and dist[j]+1==dist[i])
        for i in range(n))
    return tuple(x),plan['mass'],dict(z=z,thresholds=u,parent=parent,dist=tuple(dist))


def threshold_cdf_cut(plan,physical_upper):
    """Original per-color thresholds defining the physical lower rectangle."""
    P,D,K,C=(plan[k] for k in ('perm','scale','mult','paths'))
    u=tuple(map(F,physical_upper))
    if len(u)!=len(P) or min(u)<0:
        raise ValueError("physical rectangle bounds must be nonnegative")
    z=[u[j]/D[i] for i,j in enumerate(P)]
    return tuple(min(z[i]/C[i][j] for i in range(len(z)) if C[i][j]>0)/K[j]
                 for j in range(len(z)))


def atomic_pushforward(plan,curvatures):
    if len(curvatures)!=len(plan['perm']):
        raise ValueError("one threshold list per color required")
    v=[[(F(t),F(w)) for t,w in V] for V in curvatures]
    if any(t<0 or w<0 for V in v for t,w in V):
        raise ValueError("thresholds and masses must be nonnegative")
    out=defaultdict(F)
    for ts in product(*v):
        x,w=threshold_atom(plan,[t for t,m in ts])
        w*=prod(m for t,m in ts)
        if w:
            out[x]+=w
    return dict(sorted(out.items()))


if __name__=="__main__":
    q=F(1,2)
    P=normalize(((1,q,q),(q,1,q),(q,q,1)))
    Q=normalize(((1,1,q),(q,1,1),(1,q,1)))
    assert P['blocks']==((0,),(1,),(2,)) and P['optimal_count']==1
    assert Q['blocks']==((0,1,2),) and Q['optimal_count']==2
    assert threshold_atom(P,(3,4,5))==((3,4,5),F(1,6))
    assert threshold_atom(Q,(3,4,5))==((5,5,5),F(1,6))
    print("A207: three-color open window and pairwise-open/three-way-collapse controls pass")
