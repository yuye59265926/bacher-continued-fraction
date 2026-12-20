"""A175: rational incoming-face certificate for finite convex analytic maxima.

Supply active-branch gradients and bases of the true affine-normal germs of
each branch, not Hessian images. A choice uses one branch (ordinary) or an
ordered pair (jump) per color. Geometry and analyticity are promises.
A161 provides exact rank/kernel. Exhaustive small-certificate routines.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from analytic_seam_contact import rank, kernel


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Q(0))


def diff(a,b):
    return tuple(x-y for x,y in zip(a,b))


def solve(A,b):
    n=len(b)
    M=[list(map(Q,r))+[Q(x)] for r,x in zip(A,b)]
    for i in range(n):
        j=next((j for j in range(i,n) if M[j][i]),None)
        if j is None:
            return None
        M[i],M[j]=M[j],M[i]
        p=M[i][i]
        M[i]=[x/p for x in M[i]]
        for j in range(n):
            if j!=i and M[j][i]:
                p=M[j][i]
                M[j]=[a-p*b for a,b in zip(M[j],M[i])]
    return tuple(r[-1] for r in M)


def strict_separator(gaps,n):
    """Positive pairing with each gap, or a nonnegative zero convex combo."""
    C=tuple(tuple(map(Q,v)) for v in gaps)
    if any(len(v)!=n for v in C):
        raise ValueError("gap vector length")
    if not C:
        return dict(direction=(Q(0),)*n,balance=None)
    # Enumerate the affinely independent support of the closest convex-hull
    # point. Caratheodory assures coverage, including at the origin.
    for r in range(1,min(len(C),n+1)+1):
        for I in combinations(range(len(C)),r):
            a=C[I[0]]
            D=tuple(diff(C[i],a) for i in I[1:])
            z=solve([[dot(u,v) for v in D] for u in D],[-dot(u,a) for u in D])
            if z is None:
                continue
            weights=(1-sum(z),)+z
            if any(q<0 for q in weights):
                continue
            c=tuple(sum(w*C[i][j] for w,i in zip(weights,I)) for j in range(n))
            if not any(c):
                return dict(direction=None,balance=tuple(zip(I,weights)))
            norm=dot(c,c)
            if all(dot(c,v)>=norm for v in C):
                return dict(direction=c,balance=None)
    raise AssertionError("closest-point support missing")


def prepare(gradients,affine_normals):
    G=tuple(tuple(tuple(map(Q,p)) for p in slots) for slots in gradients)
    A=tuple(tuple(tuple(tuple(map(Q,p)) for p in rows) for rows in slots)
            for slots in affine_normals)
    d=len(G)
    if (not d or len(A)!=d or any(not g or len(g)!=len(a) for g,a in zip(G,A))
            or any(len(v)!=d for g in G for v in g)
            or any(len(v)!=d for slots in A for rows in slots for v in rows)):
        raise ValueError("invalid active branch data")
    return G,A,d


def choice_certificate(gradients,affine_normals,choice):
    G,A,d=prepare(gradients,affine_normals)
    C=tuple(tuple(c) for c in choice)
    if len(C)!=d or any(len(c) not in (1,2) or len(c)!=len(set(c)) or
                        any(j<0 or j>=len(G[i]) for j in c) for i,c in enumerate(C)):
        raise ValueError("one ordinary index or distinct pair per slot")
    S=tuple(i for i,c in enumerate(C) if len(c)==2)
    O=tuple(i for i,c in enumerate(C) if len(c)==1)
    P=tuple(diff(G[i][C[i][1]],G[i][C[i][0]]) for i in S)
    if rank(P,d)!=len(S):
        return dict(mode="jump_rank")
    for r in range(1,len(O)+1):
        for I in combinations(O,r):
            if rank(P+tuple(v for i in I for v in A[i][C[i][0]]),d)<len(S)+r:
                return dict(mode="tangent_rank",deficit=I)
    E=kernel(P,d)
    labels=tuple((i,j) for i in range(d) for j in range(len(G[i])) if j not in C[i])
    H=tuple(diff(G[i][C[i][0]],G[i][j]) for i,j in labels)
    q=strict_separator([[dot(e,h) for e in E] for h in H],len(E))
    if q["direction"] is None:
        return dict(mode="no_strict_incoming",normal_slots=S,
                    conflicting_gaps=tuple((labels[j],s) for j,s in q["balance"]))
    v=tuple(sum(z*e[j] for z,e in zip(q["direction"],E)) for j in range(d))
    assert all(dot(v,p)==0 for p in P) and all(dot(v,h)>0 for h in H)
    return dict(mode="strict_face",normal_slots=S,chosen=C,direction=v,
                margins=tuple((l,dot(v,h)) for l,h in zip(labels,H)))


def search_strict_faces(gradients,affine_normals):
    G,A,d=prepare(gradients,affine_normals)
    all_rows=tuple(tuple(v for sl in A[i] for v in sl)+
                   tuple(diff(p,G[i][0]) for p in G[i][1:]) for i in range(d))
    for r in range(1,d+1):
        for I in combinations(range(d),r):
            if rank(tuple(v for i in I for v in all_rows[i]),d)<r:
                return dict(mode="not_extreme",true_deficit=I)
    options=tuple(tuple((j,) for j in range(len(g)))+
                  tuple(combinations(range(len(g)),2)) for g in G)
    counts={}
    for C in product(*options):
        x=choice_certificate(G,A,C)
        status=x["mode"]
        if status=="strict_face":
            return x
        counts[status]=counts.get(status,0)+1
    return dict(mode="unresolved_by_first_order",failed=counts)


def separated_vertex_fans(gradients):
    G=tuple(tuple(tuple(map(Q,p)) for p in group) for group in gradients)
    d=len(G)
    if not d or any(not g or any(len(v)!=d for v in g) for g in G):
        raise ValueError("invalid branch data")
    diffs=tuple(tuple(diff(p,g[0]) for p in g[1:]) for g in G)
    ranks=tuple(rank(v,d) for v in diffs)
    if rank(tuple(v for group in diffs for v in group),d)!=sum(ranks):
        return dict(ok=False,reason="non_direct_sum",ranks=ranks)
    for i,g in enumerate(G):
        for j,p in enumerate(g):
            S=strict_separator([diff(p,q) for k,q in enumerate(g) if j!=k],d)
            if S["direction"] is None:
                return dict(ok=False,reason="not_unique_vertex",slot=i,branch=j,ranks=ranks)
    return dict(ok=True,ranks=ranks)
