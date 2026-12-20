"""A180: rational angular-center certificates for the smooth offset model.

Use true trace affine-normal bases and actual center flags/displacements.
This does not establish smooth curvature or convex phases from data.
Sphere Hessian routine needs a verified rational norm. A161 + A179.
"""
from fractions import Fraction as Q
from itertools import combinations,product
from math import factorial
from analytic_seam_contact import rank,kernel
from shifted_normal_fan import contact_partition


def sphere_angular_hess(r,length):
    r=tuple(map(Q,r)); L=Q(length)
    if len(r)<2 or L<=0 or sum(a*a for a in r)!=L*L:
        raise ValueError("supply the exact nonzero rational norm in m>=2")
    return tuple(tuple((L*L*(i==j)-r[i]*r[j])/(L**3) for j in range(len(r)))
                 for i in range(len(r)))


def center_route(centered,radials,tangent,k,normal_slots=None):
    d=len(radials);m=d-k
    Z=set(centered)
    T=[tuple(tuple(map(Q,v)) for v in C) for C in tangent]
    R=[tuple(map(Q,v)) for v in radials]
    if k not in (0,1,2) or m<2 or len(T)!=d or any(not 0<=i<d for i in Z):
        raise ValueError("implemented center argument needs k<=2 and m>=2")
    if any(len(v)!=m for v in R) or any(len(v)!=k for C in T for v in C):
        raise ValueError("bad ambient data")
    if any((i in Z)==any(r) for i,r in enumerate(R)):
        raise ValueError("centers must have zero radial; elsewhere nonzero")
    origin=(Q(0),)*m
    normals=[]
    for i,r in enumerate(R):
        if i in Z:
            nb=tuple(tuple(Q(j==l) for l in range(m)) for j in range(m))
        else:
            nb=tuple(kernel([r],m))
        normals.append((origin,)+nb)
    if normal_slots is None:
        C=contact_partition(normals,T,k)
        if C is None:
            return dict(mode="not_extreme_in_model")
        I=C["normal_slots"]
    else:
        I=tuple(sorted(set(normal_slots)))
        if len(I)!=m or any(not 0<=i<d for i in I):
            raise ValueError("need m valid normal slots")
        X=tuple(i for i in range(d) if i not in I)
        if not any(rank(V,m)==m for V in product(*(normals[i][1:] for i in I))):
            raise ValueError("chosen normal slots lack independent true normals")
        if not any(rank(V,k)==k for V in product(*(T[j] for j in X))):
            raise ValueError("chosen tangent slots lack independent true normals")
    J=tuple(i for i in range(d) if i not in I)
    if set(I)<=Z:
        return dict(mode="center_sheet",normal_slots=I,tangent_slots=J)
    if len(Z.intersection(J))<=1:
        return dict(mode="angular",normal_slots=I,tangent_slots=J)
    # Now k=2, both ordinary colors centered, all off-center colors normal.
    for i in I:
        if i in Z or not rank(T[i],2):
            continue
        j=next(j for j in J if any(rank(V,2)==2 for V in product(T[i],T[j])))
        l=next(l for l in J if l!=j)
        K=tuple(sorted((set(I)-{i})|{l}))
        L=tuple(sorted((i,j)))
        return dict(mode="swap_sheet" if set(K)<=Z else "swap_angular",
                    normal_slots=K,tangent_slots=L,swapped=(i,l))
    return dict(mode="affine_trace_reduction",normal_slots=I,tangent_slots=J,
                affine_offcenter=next(i for i in I if i not in Z))


def angular_factors(H,k):
    """By partition, the factor multiplying each complementary trace MA.
    Caller supplies actual normal angular Hessians (not touching cones).
    Uses A170 only here.
    """
    from transverse_level_density import mixed_det
    from curved_contact_bridge import inertia
    d=len(H);m=d-k
    if not 0<=k<=d or not d or any(len(h)!=m or any(len(r)!=m for r in h)
                                 for h in H):
        raise ValueError("bad angular block dimensions")
    if m and any(inertia(h)[1] for h in H):
        raise ValueError("negative angular block")
    c=Q(factorial(m)*factorial(k),factorial(d))
    return {I:c*mixed_det([H[i] for i in I]) for I in combinations(range(d),m)}
