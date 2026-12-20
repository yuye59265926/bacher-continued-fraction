"""A169: exact colored hinge localization and planar mixed atoms.

Slope-family input: each slot is a finite slope list with common zero
intercept (homogeneous), or common -theta intercept plus the extra zero
affine function (hinge). Highly exponential in raw slope-list size.
Dependency: A167 for exact planar hull and area.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from cap_gauge_certificate import hull,area


def _normal(rows,d):
    A=sorted(set(tuple(map(Q,v)) for v in rows))
    if not A or any(len(v)!=d for v in A):
        raise ValueError("nonempty slope set of width d")
    return A


def _inverse(M):
    d=len(M)
    A=[list(map(Q,r))+[Q(int(i==j)) for j in range(d)] for i,r in enumerate(M)]
    for k in range(d):
        s=next((i for i in range(k,d) if A[i][k]),None)
        if s is None:
            return None
        A[k],A[s]=A[s],A[k]
        p=A[k][k]
        A[k]=[t/p for t in A[k]]
        for j in range(d):
            if j!=k and A[j][k]:
                q=A[j][k]
                A[j]=[a-q*b for a,b in zip(A[j],A[k])]
    return [r[d:] for r in A]


def colored_radius(slopes, radii):
    """Box radius for all mixed atoms.

    radii[i]=None for homogeneous slot, else allowed absolute hinge
    threshold. Return None when no colorful row transversal is possible.
    """
    d=len(slopes)
    if d<1 or len(radii)!=d:
        raise ValueError("slot count")
    rows=[]
    for S,eta in zip(slopes,radii):
        S=_normal(S,d)
        D={}
        for u,v in combinations(S,2):
            z=tuple(x-y for x,y in zip(u,v))
            if any(z):
                D[z]=Q(0)
        if eta is not None:
            eta=Q(eta)
            if eta<0:
                raise ValueError("negative threshold radius")
            for u in S:
                if any(u):
                    D[u]=max(D.get(u,Q(0)),eta)
        rows.append(list(D.items()))
    best=None
    for choice in product(*rows):
        M,delta=zip(*choice)
        inv=_inverse(M)
        if inv is not None:
            b=max(sum(abs(c)*a for c,a in zip(row,delta)) for row in inv)
            best=b if best is None else max(best,b)
    return best


def _affine_piece(S,theta):
    if theta is None:
        return [(v,Q(0)) for v in S]
    return [(v,-Q(theta)) for v in S]+[((Q(0),Q(0)),Q(0))]


def _dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def _active(P,x):
    h=max(_dot(v,x)+c for v,c in P)
    return hull([v for v,c in P if _dot(v,x)+c==h])


def planar_atoms(slopes, thresholds):
    """Exact {(x,y): normalized mixed atom mass} for two planar slots."""
    if len(slopes)!=2 or len(thresholds)!=2:
        raise ValueError("two planar slots required")
    pieces=[_affine_piece(_normal(S,2),a) for S,a in zip(slopes,thresholds)]
    eq=[[(tuple(a-b for a,b in zip(u,v)),c2-c1) for (u,c1),(v,c2)
         in combinations(P,2) if u!=v] for P in pieces]
    candidates=set()
    for (a,c),(b,d) in product(*eq):
        det=a[0]*b[1]-a[1]*b[0]
        if det:
            candidates.add(((c*b[1]-a[1]*d)/det,(a[0]*d-c*b[0])/det))
    out={}
    for x in sorted(candidates):
        P,Qg=(_active(S,x) for S in pieces)
        PQ=hull([(a+c,b+d) for (a,b),(c,d) in product(P,Qg)])
        W=(area(PQ)-area(P)-area(Qg))/2
        if W:
            out[x]=W
    return out


if __name__=="__main__":
    P=[[(-1,1),(1,1)],[(-1,-1),(1,-1)]]
    assert planar_atoms(P,[-2,-3])=={(0,-2):Q(1),(0,3):Q(1)}
    assert colored_radius(P,[2,3])==3
    print("A169 minimal example OK")

