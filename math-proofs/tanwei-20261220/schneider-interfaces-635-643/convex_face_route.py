"""A162: exact route certificates for the convex-face Hall lemma.

Each normal-space generator is a row of d rationals. Each lower tangent
generator is a row of d-1 rationals. This verifies linear hypotheses
only, never analytic convexity, genericity, or existence of a face.
Dependency: analytic_seam_contact.py (A161; exact rank/kernel).
"""
from fractions import Fraction as Q
from itertools import combinations
from analytic_seam_contact import rank, kernel


def _sum(spaces, ids):
    return [v for i in ids for v in spaces[i]]


def _same(a,b,n):
    return rank(a,n)==rank(b,n)==rank(a+b,n)


def _dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def _defect(spaces,n):
    for k in range(1,len(spaces)+1):
        for ids in combinations(range(len(spaces)),k):
            r=rank(_sum(spaces,ids),n)
            if r<k:
                return ids,r
    return None


def _norm(spaces, width):
    out=[list(tuple(map(Q,v)) for v in space) for space in spaces]
    if any(len(v)!=width for space in out for v in space):
        raise ValueError("generator width does not match model")
    return out


def convex_face_route(lower, upper, tangent_lower, jumps):
    """Certified route or true-space Hall deficit; assumptions verified locally.

    Returns a dictionary with route lower, upper, seam, or hall_failure.
    A malformed/incompatible datum raises ValueError instead of implying
    zero mass. The regular convex-face theorem supplies the hypotheses.
    """
    n=len(jumps)
    if n<2 or len(lower)!=n or len(upper)!=n or len(tangent_lower)!=n:
        raise ValueError("need d slots in dimension d >= 2")
    lower=_norm(lower,n)
    upper=_norm(upper,n)
    tangent_lower=_norm(tangent_lower,n-1)
    e=(Q(0),)*(n-1)+(Q(1),)
    effective=[]
    for i,(l,u,b,j) in enumerate(zip(lower,upper,tangent_lower,jumps)):
        v=l+u+([e] if j else [])
        if not _same(v, l+([e] if rank(v,n)>rank(l,n) else []), n):
            raise ValueError(f"slot {i}: effective completion is not along e")
        if not _same([r[:-1] for r in l] + b, [r[:-1] for r in l], n-1):
            raise ValueError(f"slot {i}: lower tangent curvature unsupported")
        if rank(l+[e],n)>rank(l,n) and not _same([r[:-1] for r in l],b,n-1):
            raise ValueError(f"slot {i}: transverse lower slot lost tangent support")
        effective.append(v)
    flaw=_defect(effective,n)
    if flaw is not None:
        return {"route":"hall_failure","defect":flaw}
    lower_flaw=_defect(lower,n)
    if lower_flaw is None:
        return {"route":"lower","tight":()}
    k=set(lower_flaw[0])
    for m in range(1,n+1):
        for ids in combinations(range(n),m):
            v=_sum(effective, ids)
            r=rank(v,n)
            if r==m and rank(v+[e],n)==r:
                k.intersection_update(ids)
    k=tuple(sorted(k))
    v_k=_sum(effective,k)
    l_k=_sum(lower,k)
    if (not k or rank(v_k,n)!=len(k) or rank(v_k+[e],n)!=len(k)
        or rank(l_k,n)!=len(k)-1 or rank(l_k+[e],n)!=len(k)):
        raise ValueError("inconsistent minimum normal tight family")
    face=kernel(v_k,n)
    if any(w[-1] for w in face):
        raise ValueError("face is not tangent")
    def project(rows):
        return [tuple(_dot(r,w) for w in face) for r in rows]
    for i in range(n):
        if i not in k:
            actual=project(effective[i])
            for rows in (lower[i],upper[i],[r+(Q(0),) for r in tangent_lower[i]]):
                if not _same(actual,project(rows),len(face)):
                    raise ValueError(f"slot {i}: quotient is not trace-saturated")
    hit=next((i for i in k if jumps[i]),None)
    if hit is not None:
        if _defect([b for i,b in enumerate(tangent_lower) if i!=hit], n-1):
            raise ValueError("missing seam transversal")
        return {"route":"seam","tight":k,"jump":hit,"face":face}
    if _defect(upper,n):
        raise ValueError("missing upper transversal")
    return {"route":"upper","tight":k,"face":face}


if __name__=="__main__":
    x,s=(1,0),(0,1)
    assert convex_face_route([[x],[x]], [[x,s],[x]], [[(1,)],[(1,)]],
                             [False,False])["route"]=="upper"
    print("A162 minimal example OK")
