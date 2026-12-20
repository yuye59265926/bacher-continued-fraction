"""A174: exact mixed MA on a supplied smooth stratum, rational polytopes.

Input slot point lists in the vertical dual coordinates, one k-by-k trace
Hessian per slot, and m k-by-k graph-coordinate Hessians. d slots, k=d-m.
Density is relative to horizontal graph coordinates. No stratum, traces,
or subgradients are inferred. Standard-library fractions; A156 + A170.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
from curved_contact_bridge import inertia
from transverse_level_density import det, mixed_det


def dot(u,v):
    return sum((a*b for a,b in zip(u,v)),Q(0))


def diff(u,v):
    return tuple(a-b for a,b in zip(u,v))


def sq(A,k):
    A=tuple(tuple(map(Q,r)) for r in A)
    if len(A)!=k or any(len(r)!=k for r in A) or any(A[i][j]!=A[j][i] for i in range(k) for j in range(i)):
        raise ValueError("need symmetric k-square matrices")
    return A


def prepare(points, trace_hess, graph_hess):
    P=tuple(tuple(tuple(map(Q,p)) for p in C) for C in points)
    n=len(P)
    G=list(graph_hess)
    m=len(G)
    k=n-m
    if not n or k<0 or any(not C or len(set(C))!=len(C) for C in P) or any(len(v)!=m for C in P for v in C):
        raise ValueError("need nonempty distinct point configurations in m dimensions")
    A=tuple(sq(M,k) for M in trace_hess)
    G=tuple(sq(M,k) for M in G)
    if len(A)!=n:
        raise ValueError("need one trace Hessian per color")
    B=tuple(tuple(tuple(tuple(A[i][a][b]-sum(v[h]*G[h][a][b] for h in range(m))
                              for b in range(k)) for a in range(k)) for v in C)
            for i,C in enumerate(P))
    if k and any(inertia(M)[1] for rows in B for M in rows):
        raise ValueError("a slope gives a non-PSD true tangent trace")
    return P,B,k,m


def lower_slope(rows,rhs,D):
    # exact Cramer solve; dimensions are normal dimension, not ambient.
    m=len(rows)
    return tuple(det([[rhs[i] if j==a else rows[i][j] for j in range(m)]
                      for i in range(m)])/D for a in range(m))


def regular_cells(P,heights,m):
    W=tuple(tuple(map(Q,h)) for h in heights)
    if len(W)!=len(P) or any(len(w)!=len(C) for w,C in zip(W,P)):
        raise ValueError("need a height for each point, in configuration order")
    # A full normal cell supplies m independent within-color differences.
    # Enumerate candidate simplex subsets of total size n+m.
    def search(i, left, faces):
        if i==len(P):
            if left==0:
                yield tuple(faces)
            return
        for r in range(min(left,len(P[i])-1)+1):
            for F in combinations(range(len(P[i])),r+1):
                yield from search(i+1,left-r,faces+[F])
    seen=set()
    for Fs in search(0,m,[]):
        E=[]; rhs=[]
        for i,F in enumerate(Fs):
            for j in F[1:]:
                E.append(diff(P[i][j],P[i][F[0]]))
                rhs.append(W[i][F[0]]-W[i][j])
        J=det(E)
        if not J:
            continue
        slope=lower_slope(E,rhs,J)
        active=[]
        for C,w in zip(P,W):
            values=tuple(dot(slope,v)+h for v,h in zip(C,w))
            v0=min(values)
            active.append(tuple(i for i,v in enumerate(values) if v==v0))
        active=tuple(active)
        if any(not set(a).issubset(b) for a,b in zip(Fs,active)):
            continue
        if active!=Fs:
            raise ValueError("nongeneric lower cell; supply different lifting heights")
        if Fs not in seen:
            seen.add(Fs)
            yield Fs,abs(J)


def stratum_density(points,trace_hess,graph_hess,lift_heights):
    P,B,k,m=prepare(points,trace_hess,graph_hess)
    n=len(P)
    terms=[]
    for faces,J in regular_cells(P,lift_heights,m):
        if any(len(F)>2 for F in faces):
            continue
        normal=tuple(i for i,F in enumerate(faces) if len(F)==2)
        tangent=[B[i][F[0]] for i,F in enumerate(faces) if len(F)==1]
        value=Q(factorial(k),factorial(n))*J*mixed_det(tangent)
        terms.append((faces,normal,value))
    return dict(density=sum((r[2] for r in terms),Q(0)), squarefree_cells=tuple(terms))


def stratum_witness(points,trace_hess,graph_hess):
    """A positive cell and certified lower bound; no lifting needed.
    Row-rank positivity for point-hulls only, not unknown participating slopes.
    """
    P,B,k,m=prepare(points,trace_hess,graph_hess)
    n=len(P)
    ids=range(n)
    for I in combinations(ids,m):
        Jset=tuple(i for i in ids if i not in I)
        # determinant nonzero for some difference pair iff it works
        # for differences from any fixed base vertex/point.
        for ends in product(*(range(1,len(P[i])) for i in I)):
            D=abs(det([diff(P[i][j],P[i][0]) for i,j in zip(I,ends)]))
            if not D:
                continue
            for js in product(*(range(len(P[i])) for i in Jset)):
                Md=mixed_det([B[i][j] for i,j in zip(Jset,js)])
                if Md>0:
                    C={i:(0,j) for i,j in zip(I,ends)}
                    C.update({i:(j,) for i,j in zip(Jset,js)})
                    return dict(cell=tuple(C[i] for i in ids), normal_slots=I,
                                lower=Q(factorial(k),factorial(n))*D*Md)
    return None
