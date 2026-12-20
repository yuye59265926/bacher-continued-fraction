"""Curved single-jump mixed MA certificates (#637), exact rational.
Requires A156 curved_contact_bridge and A157 shared_shear_bridge.
Full matrix input is in interface tangent+vertical coordinates; output is
for the supplied jets, not an automatic assertion of geometric regularity.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
from curved_contact_bridge import basis, hall_deficits, inertia
from shared_shear_bridge import mixed_discriminant


def _mat(A,n):
    A=tuple(tuple(map(Q,r)) for r in A)
    if len(A)!=n or any(len(r)!=n for r in A) or any(A[i][j]!=A[j][i] for i in range(n) for j in range(i)):
        raise ValueError("need square symmetric matrix")
    return A


def _top(A):
    return tuple(row[:-1] for row in A[:-1])


def _add(A,B):
    return tuple(tuple(x+y for x,y in zip(a,b)) for a,b in zip(A,B))


def _dot(v,w):
    return sum((x*y for x,y in zip(v,w)),Q(0))


def _kernel(A,n):
    rows=[list(v) for v in _mat(A,n)]
    i=0
    piv=[]
    for j in range(n):
        p=next((h for h in range(i,n) if rows[h][j]),None)
        if p is None:
            continue
        rows[i],rows[p]=rows[p],rows[i]
        div=rows[i][j]
        rows[i]=[x/div for x in rows[i]]
        for h in range(n):
            if h!=i and rows[h][j]:
                c=rows[h][j]
                rows[h]=[x-c*y for x,y in zip(rows[h],rows[i])]
        piv.append(j)
        i+=1
    out=[]
    for j in range(n):
        if j not in piv:
            v=[Q(0)]*n
            v[j]=Q(1)
            for k,h in enumerate(piv):
                v[h]=-rows[k][j]
            out.append(tuple(v))
    return tuple(out)


def surface_density(minus,plus,jumps):
    """Normalized mixed MA density relative to dy, not Euclidean area.
    minus/plus supply just the (d-1)-square tangential Hessian blocks.
    """
    jumps=tuple(map(Q,jumps))
    d=len(jumps)
    if d<2 or any(q<0 for q in jumps):
        raise ValueError("need nonnegative jumps and d >= 2")
    X,Y=(tuple(_mat(A,d-1) for A in f) for f in (minus,plus))
    if len(X)!=d or len(Y)!=d or any(inertia(A)[1] for A in X+Y):
        raise ValueError("need d PSD blocks on both sides")
    out=Q(0)
    for i,q in enumerate(jumps):
        if not q:
            continue
        J=tuple(j for j in range(d) if j!=i)
        for flags in product((0,1),repeat=d-1):
            r=sum(flags)
            T=tuple(Y[j] if flag else X[j] for j,flag in zip(J,flags))
            out+=q*mixed_discriminant(T)*Q(factorial(r)*factorial(d-1-r),d*factorial(d))
    return out


def virtual_jump_certificate(minus,plus,jumps,graph_hessian):
    """Compute virtual Hall, limiting bulk masses and exact seam mass.

    If only virtual Hall is positive, report the minimal normal-tight core
    and compressed curvature. Such jets may occur at an exceptional point;
    using the local support theorem requires a neighborhood and selection
    of a regular trace-rank point. Neither regularity nor contact inferred.
    """
    jumps=tuple(map(Q,jumps))
    d=len(jumps)
    if d<2 or any(q<0 for q in jumps):
        raise ValueError("need nonnegative jumps and d >= 2")
    X,Y=(tuple(_mat(A,d) for A in f) for f in (minus,plus))
    G=_mat(graph_hessian,d-1)
    if len(X)!=d or len(Y)!=d or any(inertia(A)[1] for A in X+Y):
        raise ValueError("need d PSD jets per side")
    e=(Q(0),)*(d-1)+(Q(1),)
    for i,q in enumerate(jumps):
        if any(X[i][j][k]-Y[i][j][k]!=q*G[j][k] for j in range(d-1) for k in range(d-1)):
            raise ValueError("incompatible tangential jump")
        if not q and X[i][-1][:-1]!=Y[i][-1][:-1]:
            raise ValueError("need matching tangent derivative in no-jump slot")
    V=tuple(basis(a+b+((e,) if q else ())) for a,b,q in zip(X,Y,jumps))
    defects=hall_deficits(V)
    dminus,dplus=mixed_discriminant(X),mixed_discriminant(Y)
    ds=surface_density(map(_top,X),map(_top,Y),jumps)
    out=dict(volume_minus=dminus,volume_plus=dplus,surface=ds,
             virtual_deficits=defects,core=None,compressed_inertia=None,
             regular_trace_obstruction=None)
    if defects or dminus or dplus or ds:
        return out
    sets=[]
    for r in range(1,d+1):
        for I in combinations(range(d),r):
            A=basis(v for i in I for v in V[i])
            if len(A)==r and len(basis(A+(e,)))==r:
                sets.append(set(I))
    I=tuple(sorted(set.intersection(*sets))) if sets else ()
    assert I and not any(jumps[i] for i in I)
    # F=ker sum of trace PSD blocks in the dual tangent frame.
    C=tuple(tuple(sum((X[i][j][k] for i in I),Q(0)) for k in range(d-1))
            for j in range(d-1))
    F=_kernel(C,d-1)
    Z=[[_dot(u,tuple(_dot(row,v) for row in G)) for v in F] for u in F]
    p,m,z=inertia(Z)
    out.update(core=I,compressed_inertia=(p,m,z),
         regular_trace_obstruction=("both-curvature-signs" if p and m else
            "would-need-bulk-minus" if p else "would-need-bulk-plus" if m else "would-need-some-bulk"))
    return out
