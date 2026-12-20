"""A164: opposition/uncrossing certificates for a jump-free analytic seam.

All rows carry exact rational coordinates.  The geometric hypothesis
(regular common traces, actual/analytic affine data) is not inferred or
certified by a finite rank list.  Dependency: A161.
"""
from itertools import combinations
from fractions import Fraction as Q
from analytic_seam_contact import rank


def _rows(spaces, n):
    out=[[tuple(map(Q,v)) for v in sub] for sub in spaces]
    if any(len(v)!=n for sub in out for v in sub):
        raise ValueError("coordinate width")
    return out


def _span(spaces, subset):
    return [v for i in subset for v in spaces[i]]


def _failure(spaces, n):
    for k in range(1,len(spaces)+1):
        for ids in combinations(range(len(spaces)),k):
            r=rank(_span(spaces,ids),n)
            if r<k:
                return ids,r
    return None


def trace_uncrossing(trace, below_ids, above_ids):
    """The two possible trace-rank witnesses, independent of phase geometry.

    The appropriate contact rank, proved geometrically, is b_R for the
    intersection R or at most b_U+1 for the union U.
    """
    d=len(trace)
    if d<2:
        raise ValueError("need d slots in dimension d>=2")
    trace=_rows(trace,d-1)
    I,J=set(below_ids),set(above_ids)
    if not I or not J or any(i<0 or i>=d for i in I|J):
        raise ValueError("nonempty valid groups")
    R,U=I&J,I|J
    def b(K):
        return rank(_span(trace, sorted(K)),d-1)
    bI,bJ,bR,bU=map(b,(I,J,R,U))
    if bI>=len(I) or bJ>=len(J):
        raise ValueError("expected two trace deficits")
    if bR<len(R):
        kind="intersection"
        slots=tuple(sorted(R))
        upper_bound=bR
    elif bU+1<len(U):
        kind="union"
        slots=tuple(sorted(U))
        upper_bound=bU+1
    else:
        raise ArithmeticError("submodular rank contradiction")
    return {"kind":kind,"slots":slots,"bound":upper_bound,
            "trace_ranks":(bI,bJ,bR,bU)}


def two_phase_audit(trace, minus, plus):
    """On actual affine data, route to a phase or certify true Hall failure.

    For incompatible data report a failed intermediate hypothesis, not an
    inference about zero mass or about the geometric conjecture.
    """
    d=len(trace)
    if d<2 or len(minus)!=d or len(plus)!=d:
        raise ValueError("need d slots")
    trace=_rows(trace,d-1)
    minus=_rows(minus,d)
    plus=_rows(plus,d)
    vm=_failure(minus,d)
    if vm is None:
        return {"kind":"minus"}
    vp=_failure(plus,d)
    if vp is None:
        return {"kind":"plus"}
    both=[m+p for m,p in zip(minus,plus)]
    I,J=vm[0],vp[0]
    e=(Q(0),)*(d-1)+(Q(1),)
    for spaces,K,q in ((minus,I,vm[1]),(plus,J,vp[1])):
        r=rank(_span(both,K),d)
        if r<len(K):
            return {"kind":"direct","slots":K,"bound":r}
        if rank(_span(spaces,K)+[e],d)!=q+1 or q!=rank(_span(trace,K),d-1):
            raise ValueError("opposed deficit is not a transverse full slice")
    out=trace_uncrossing(trace,I,J)
    r=rank(_span(both,out["slots"]),d)
    if r>out["bound"]:
        raise ValueError("contact rank failed to realize the trace witness")
    return out


if __name__=="__main__":
    x,y,s=(1,0,0),(0,1,0),(0,0,1)
    assert two_phase_audit([[(1,0)],[(1,0)],[(0,1)]],
                           [[x],[x],[y]],[[x,s],[x],[y]])["kind"]=="plus"
    print("A164 minimal example OK")
