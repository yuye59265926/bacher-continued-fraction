"""A163: exact two-side Hall certificate with a one-sided affine anchor.

Input is rational normal generators, NOT Hessians in place of affine data.
The last coordinate vector is the common normal covector.  Analytic/convex
geometry is a promise and is not checked here.  Dependency: A161.
"""
from fractions import Fraction as Q
from itertools import combinations
from analytic_seam_contact import rank, kernel


def _all(spaces, ids):
    return [v for i in ids for v in spaces[i]]


def _deficient(spaces, n):
    for k in range(1,len(spaces)+1):
        for ids in combinations(range(len(spaces)),k):
            r=rank(_all(spaces,ids),n)
            if r<k:
                return ids,r
    return None


def _equal(a,b,n):
    return rank(a,n)==rank(b,n)==rank(a+b,n)


def _norm(spaces,n):
    ans=[[tuple(map(Q,v)) for v in space] for space in spaces]
    if any(len(v)!=n for s in ans for v in s):
        raise ValueError("invalid normal vector dimension")
    return ans


def anchored_hall_route(anchor, unanchored):
    """Certificate for exact formal affine spaces at a regular seam point.

    The slots passed must be orthogonal complements of the affine spaces.
    Outputs 'unanchored', 'anchor' (plus minimal tight/face certificate),
    or 'hall_failure' for the jointly effective spaces. A violated
    conditional algebraic hypothesis raises ValueError.
    """
    n=len(anchor)
    if n<2 or len(unanchored)!=n:
        raise ValueError("need d slots in dimension d >= 2")
    anchor=_norm(anchor,n)
    other=_norm(unanchored,n)
    e=(Q(0),)*(n-1)+(Q(1),)
    both=[]
    for i,(lo,up) in enumerate(zip(anchor,other)):
        v=lo+up
        if not _equal(v,up,n) and not _equal(v,up+[e],n):
            raise ValueError(f"slot {i}: opposite completion is not along e")
        if rank(up+[e],n)>rank(up,n) and not _equal(lo,v,n):
            raise ValueError(f"slot {i}: transverse opposite must anchor")
        both.append(v)
    flaw=_deficient(both,n)
    if flaw:
        return {"route":"hall_failure","defect":flaw}
    flaw=_deficient(other,n)
    if flaw is None:
        return {"route":"unanchored","tight":()}
    k=set(flaw[0])
    for m in range(1,n+1):
        for ids in combinations(range(n),m):
            v=_all(both,ids)
            if rank(v,n)==m and rank(v+[e],n)==m:
                k.intersection_update(ids)
    k=tuple(sorted(k))
    v_k=_all(both,k)
    up_k=_all(other,k)
    face=kernel(v_k,n)
    if (not k or len(face)!=n-len(k) or any(w[-1] for w in face)
        or rank(up_k,n)!=len(k)-1 or rank(up_k+[e],n)!=len(k)):
        raise ValueError("inconsistent minimum tight family")
    def face_proj(rows):
        return [tuple(sum(a*b for a,b in zip(v,w)) for w in face)
                for v in rows]
    for i,(lo,v) in enumerate(zip(anchor,both)):
        if i not in k and not _equal(face_proj(lo),face_proj(v),len(face)):
            raise ValueError(f"slot {i}: missing anchor face quotient")
    if _deficient(anchor,n):
        raise ValueError("anchor transversal not provided")
    return {"route":"anchor","tight":k,"face":face}


if __name__=="__main__":
    x,e=(1,0),(0,1)
    assert anchored_hall_route([[x,e],[x]],[[x],[x]])["route"]=="anchor"
    print("A163 minimal example OK")
