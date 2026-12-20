"""A182 exact joint ribbon coefficients and face-gap diagnostics.

Ribbon data: three normal potentials in a 2D vertical space. Along one
straight line their trace derivatives q_i(t) are single valued and have
supplied derivatives, while their transverse slopes are genuine intervals.
Horizontal trace MA_1 shares a base measure and is affine in the joint
normal slope: base_i + g_n*b + g_t*q. No assumptions are inferred.
Standard library only.
"""
from fractions import Fraction as Q
from itertools import permutations


def dot(u,v):
    if len(u)!=len(v):
        raise ValueError("dimension mismatch")
    return sum((a*b for a,b in zip(u,v)),Q(0))


def ribbon_coefficient(intervals,along,along_rate,base,g_normal,g_along=0):
    """Exact coefficient of the common trace measure times the line metric."""
    if any(len(x)!=3 for x in (intervals,along,along_rate,base)):
        raise ValueError("need three slots, with tangent y dimension one")
    P=tuple(tuple(map(Q,r)) for r in intervals)
    q=tuple(map(Q,along)); z=tuple(map(Q,along_rate)); a=tuple(map(Q,base))
    u,v=Q(g_normal),Q(g_along)
    if any(len(r)!=2 or r[0]>r[1] for r in P) or any(p<0 for p in z):
        raise ValueError("reversed normal interval or negative tangential slope rate")
    W=tuple(r[1]-r[0] for r in P)
    if any(a[i]+u*t+v*q[i]<0 for i,r in enumerate(P) for t in r):
        raise ValueError("trace coefficient negative on a sampled slope interval")
    C=tuple(a[i]+u*(P[i][0]+P[i][1])/2+v*q[i] for i in range(3))
    terms=tuple((i,j,k,z[i]*W[j]*C[k]/6) for i,j,k in permutations(range(3)))
    return dict(density=sum((r[3] for r in terms),Q(0)), terms=terms)


def face_gap_probe(points,ray,affine_constant,linear):
    """Diagnose an affine gap on the exposed points of a finite sample.

    A split (zero and positive) is impossible if the affine gap is globally
    nonnegative on the TRUE body, ray is its actual exposing ray, and the
    body has unique outward normal rays. Samples cannot certify these
    promises; this routine only returns exact observed diagnostics.
    """
    r=tuple(map(Q,ray)); b=tuple(map(Q,linear)); a=Q(affine_constant)
    P=tuple(tuple(map(Q,p)) for p in points)
    if not P or not any(r) or len(r)!=len(b) or any(len(p)!=len(r) for p in P):
        raise ValueError("bad face data")
    top=max(dot(r,p) for p in P)
    K=tuple(p for p in P if dot(r,p)==top)
    gaps=tuple(a+dot(b,p) for p in K)
    tested=tuple(a+dot(b,p) for p in P)
    if min(tested)<0:
        tag="negative_sample"
    elif not any(gaps):
        tag="zero_on_sample_face"
    elif min(gaps)>0:
        tag="positive_on_sample_face"
    else:
        tag="split_sample_face_requires_check"
    return dict(mode=tag,face=K,gaps=gaps)
