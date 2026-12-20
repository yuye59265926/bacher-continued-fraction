"""A165: exact seam-mass / true contact certificates at a regular trace point.

Input: X_i = B_i^-+B_i^+ in (d-1)-dimensional tangent coordinates,
strict jump flags, and the symmetric graph curvature Hessian. This
checks rational linear/quadratic data, not convex gluing or genericity
of the underlying analytic/C2 formulas. Dependencies: A156, A161.
"""
from itertools import combinations
from fractions import Fraction as Q
from analytic_seam_contact import rank, kernel
from curved_contact_bridge import inertia


def _subset_rows(mats, I):
    return [row for i in I for row in mats[i]]


def _compress(G, F):
    n=len(G)
    return [[sum(a[i]*G[i][j]*b[j] for i in range(n) for j in range(n))
             for b in F] for a in F]


def interface_certificate(trace_sums, jump, curvature):
    """Return exact seam-positive indices and regular true-contact obstructions.

    If 'true_obstruction' is present, it is a Hall deficit under the stated
    geometric premise. A silent blocker guarantees that the seam density
    is zero but need not exclude nearby positive density in an open phase.
    """
    d=len(jump)
    if d<2 or len(trace_sums)!=d or len(curvature)!=d-1:
        raise ValueError("dimension or slot count")
    n=d-1
    mats=[[list(map(Q,r)) for r in M] for M in trace_sums]
    G=[list(map(Q,r)) for r in curvature]
    signs=inertia(G)
    if any(len(M)!=n or inertia(M)[1] for M in mats):
        raise ValueError("trace sum is not tangent PSD")
    jumps={i for i,yes in enumerate(jump) if yes}
    deficit=[]
    silent=[]
    hit=None
    for k in range(1,d+1):
        for I in combinations(range(d),k):
            rows=_subset_rows(mats,I)
            b=rank(rows,n)
            if b>=k:
                continue
            deficit.append(I)
            if jumps.intersection(I):
                if b+1<k and hit is None:
                    hit={"kind":"jump_contact","slots":I,"codim":b+1}
            else:
                F=kernel(rows,n)
                r=inertia(_compress(G,F))
                silent.append((I,b,r))
                if r[0] and r[1] and hit is None:
                    hit={"kind":"silent_saddle_contact","slots":I,"codim":b}
    allowed=[i for i in sorted(jumps) if all(i in I for I in deficit)]
    return {"signature":signs,"true_obstruction":hit,"silent_blockers":silent,
            "positive_jump_slots":allowed,
            "signature_window":bool(jumps) and d-len(jumps)<=min(signs[:2])}


if __name__=="__main__":
    X=[[[2]],[[2]]]
    assert interface_certificate(X,[True,True],[[2]])["positive_jump_slots"]==[0,1]
    print("A165 minimal example OK")
