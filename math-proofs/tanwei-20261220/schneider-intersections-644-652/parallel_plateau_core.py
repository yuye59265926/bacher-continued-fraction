"""A173: exact common-line quotient core for flat-to-growing scalar endpoints.

Use true affine-normal rows A_i, not pointwise Hessian images. Provide
radial[i] = p_i when the scalar is not locally affine (possibly zero),
otherwise None. Active plateau indices must be among the former.
Rows are rational. The proof uses convex real-analytic inner functions;
this tool checks only the finite linear skeleton, not those promises.
Dependency: A161 analytic_seam_contact.py, function rank.
"""
from fractions import Fraction as Q
from itertools import combinations
from analytic_seam_contact import rank


def families(n):
    return [s for k in range(n+1) for s in combinations(range(n), k)]


def parallel_plateau_core(normals, radial, plateaus):
    normals = tuple(tuple(tuple(map(Q,v)) for v in rows) for rows in normals)
    radial = tuple(None if v is None else tuple(map(Q,v)) for v in radial)
    plateaus = tuple(sorted(set(plateaus)))
    d = len(normals)
    if (d == 0 or len(radial) != d or
            any(len(v) != d for rows in normals for v in rows) or
            any(v is not None and len(v) != d for v in radial) or
            any(i < 0 or i >= d or radial[i] is None for i in plateaus)):
        raise ValueError("require d valid slots in dimension d; all plateau rows supplied")
    extra = tuple((v,) if v is not None and any(v) else () for v in radial)
    fam = families(d)
    A = {I: tuple(v for i in I for v in normals[i]) for I in fam}
    true_fail = next((I for I in fam
                      if rank(A[I] + tuple(v for i in I for v in extra[i]),d) < len(I)), None)
    if true_fail is not None:
        return dict(mode="not_extreme", true_deficit=true_fail)
    a_fail = next((I for I in fam if rank(A[I],d) < len(I)),None)
    plateau_rows = tuple(v for i in plateaus for v in extra[i])
    if a_fail is None:
        if rank(plateau_rows,d) > 1:
            return dict(mode="outside_scope", reason="nonparallel_plateau", ordinary_hall=True)
        return dict(mode="bulk", ordinary_hall=True)
    all_rows = tuple(v for r in extra for v in r)
    if rank(all_rows,d) != 1:
        return dict(mode="outside_scope", reason="radial_rank_not_one", ordinary_hall=False)
    p = all_rows[0]
    qrank = {I: rank(A[I]+(p,),d)-1 for I in fam}
    assert all(qrank[I] >= len(I)-1 for I in fam)
    deficient = tuple(I for I in fam if qrank[I] == len(I)-1)
    K = tuple(sorted(set.intersection(*(set(I) for I in deficient))))
    assert K and K in deficient and rank(A[K],d) == len(K)-1
    W = A[K]+(p,)
    j0 = next(k for k,x in enumerate(p) if x)
    eligible = tuple(i for i in K if extra[i])
    active_core = tuple(i for i in eligible if i in plateaus)
    assert eligible
    signed_core = tuple((i, 1 if radial[i][j0]/p[j0] > 0 else -1)
                        for i in active_core)
    exterior = tuple(i for i in plateaus if i not in K and extra[i])
    assert all(rank(W+normals[i],d) > len(K) for i in exterior)
    return dict(mode="seam", ordinary_hall=False, line=p, core=K,
                all_quotient_deficits=deficient, frozen_rows=W,
                eligible=eligible, signed_plateaus=signed_core,
                exterior_plateaus=exterior)
