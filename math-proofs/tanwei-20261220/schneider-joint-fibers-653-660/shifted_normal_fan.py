"""A179: active sites and true-contact transversals in finite shifted fans.

A fan is a finite list of (normal slope p, real intercept b). All data rational.
The convexity and true affinity of horizontal phases are external promises.
A161 exact rank, A175 solve. Exhaustive finite small-configuration arithmetic.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from analytic_seam_contact import rank
from incoming_face_certificate import solve


def sub(u,v):
    return tuple(a-b for a,b in zip(u,v))


def dot(u,v):
    return sum((a*b for a,b in zip(u,v)),Q(0))


def delta(C):
    return tuple(sub(c,C[0]) for c in C[1:] if c!=C[0])


def active_fans(fans,w):
    w=tuple(map(Q,w))
    ans=[]
    for S in fans:
        C=tuple((tuple(map(Q,p)),Q(b)) for p,b in S)
        if not C or any(len(p)!=len(w) for p,b in C):
            raise ValueError("invalid fan dimension")
        level=max(dot(p,w)+b for p,b in C)
        ans.append(tuple(sorted({p for p,b in C if dot(p,w)+b==level})))
    return tuple(ans)


def normal_allocations(P,m):
    return (I for I in combinations(range(len(P)),m)
            if any(rank(R,m)==m for R in product(*(delta(P[i]) for i in I))))


def candidate_sites(fans,m):
    """All sites whose active normal spaces collectively span R^m.
    This is NOT a positivity test. Returned normal allocations separately
    enforce one jump color per independent direction.
    """
    if m<1 or not fans or len(fans)<m:
        raise ValueError("require at least m slots, m>=1")
    rows=set()
    for S in fans:
        C=tuple((tuple(map(Q,p)),Q(b)) for p,b in S)
        if not C or any(len(p)!=m for p,b in C):
            raise ValueError("bad finite fans")
        for (p,b),(q,c) in combinations(C,2):
            u=sub(p,q)
            if any(u):
                a=next(v for v in u if v)
                rows.add(tuple(v/a for v in u)+((c-b)/a,))
    W={}
    for block in combinations(sorted(rows),m):
        r=solve([v[:-1] for v in block],[v[-1] for v in block])
        if r is None or r in W:
            continue
        P=active_fans(fans,r)
        if rank(tuple(v for C in P for v in delta(C)),m)==m:
            W[r]=dict(active=P,normal_allocations=tuple(normal_allocations(P,m)))
    return dict(sorted(W.items()))


def contact_partition(normal_points,tangent_bases,k):
    """Find one normal difference per normal color and one true tangent
    covector per remaining color. Tangent bases must be those of the true
    affine normals of relative-interior trace phases, not Hessian images.
    """
    P=tuple(tuple(tuple(map(Q,p)) for p in C) for C in normal_points)
    T=tuple(tuple(tuple(map(Q,p)) for p in C) for C in tangent_bases)
    d=len(P)
    m=d-k
    if d<1 or k<0 or m<0 or len(T)!=d or any(not C for C in P) or any(
        len(v)!=m for C in P for v in C) or any(len(v)!=k for C in T for v in C):
        raise ValueError("bad normal/tangent tensor dimensions")
    for I in normal_allocations(P,m):
        J=tuple(j for j in range(d) if j not in I)
        t=next((r for r in product(*(T[j] for j in J)) if rank(r,k)==k),None)
        if t is None:
            continue
        edges=next(tuple((P[i][0],P[i][a]) for i,a in zip(I,b)) for b in
                   product(*(range(1,len(P[i])) for i in I))
                   if rank([sub(P[i][a],P[i][0]) for i,a in zip(I,b)],m)==m)
        return dict(normal_slots=I, normal_edges=edges,tangent_slots=J,
                    tangent_reps=t)
    return None
