"""A215: exact radial-fusion tests for known homogeneous roof geometry.
Squared scale inputs let the Euclidean threshold be tested without
rounding irrational radii. This tool certifies the hypothesis, not
noise-stable inversion or reconstruction of an unknown roof.
"""
from fractions import Fraction as Q
from itertools import pairwise


def threshold_case_sq(rho_sq,m_sq,d,c):
    """-1 gap, 0 critical gap, +1 covered by the sharp-chain theorem."""
    rho2,M2,d,c=map(Q,(rho_sq,m_sq,d,c))
    if not (0<rho2<1 and M2>=1 and 0<=d<c and M2*d*d<c*c):
        raise ValueError("outside 0<rho<1, 0<=d/c<1/M")
    v=rho2*M2*c*c-d*d
    return (v>0)-(v<0)


def two_step_chain_sq(rho_sq,m_sq,a_sq,d,c):
    """Squares of (near-axis/diagonal, next diagonal/near-axis)."""
    rr,mm,aa,d,c=map(Q,(rho_sq,m_sq,a_sq,d,c))
    if not (0<rr<1 and 1<=aa<=mm and 0<=d<c):
        raise ValueError("invalid scale data")
    ratios=(aa/mm,mm*rr/aa)
    if not all((d/c)**2<x<1 for x in ratios):
        raise ValueError("these two radii do not certify a strict overlap chain")
    return ratios


def euclidean_radius_sq(t,r):
    t,r=map(Q,(t,r))
    if min(t,r)<0:
        raise ValueError("use positive observation coordinates")
    return t*t+r*r


def arc_height(x,v,d,c):
    x,v,d,c=map(Q,(x,v,d,c))
    if not (x<=0 and v>0 and 0<=d<c):
        raise ValueError("invalid convex arc tail")
    a=1/(c-d)
    return d*v+v*v/(a*v-x)


def arc_beta(x,v,d,c):
    x,v,d,c=map(Q,(x,v,d,c))
    if not (x<=0 and v>0 and 0<=d<c):
        raise ValueError("invalid convex arc tail")
    a=1/(c-d)
    return v*v/(a*v-x)**2


def arc_increment(xlo,xhi,v,d,c,N):
    """True 1D right-derivative difference / 6, before known base weights."""
    return (arc_beta(xhi,v,d,c)*N(arc_height(xhi,v,d,c))
           -arc_beta(xlo,v,d,c)*N(arc_height(xlo,v,d,c)))/6


def phase_gap_bracket_sq(rho_sq,kmax):
    """Rigorous lower/upper bracket on Euclidean maximum cyclic gap ratio squared.

    Includes diagonal and all k=1..kmax actual Euclidean relative offsets.
    Missing phases are bounded by 1+rho_sq**(kmax+1) before normalization.
    When the bounds agree the largest gap is certified exactly.
    """
    rr=Q(rho_sq)
    if not (0<rr<1 and isinstance(kmax,int) and kmax>=0):
        raise ValueError("invalid squared ratio or truncation")
    end=1/rr
    def reduce(A):
        while A>=end:
            A*=rr
        return A
    phases=sorted({Q(1),end,*(reduce(1+rr**k) for k in range(kmax+1))})
    hi=max(b/a for a,b in pairwise(phases))
    tail=1+rr**(kmax+1)
    lo=max((b/a for a,b in pairwise(phases) if tail<end and a>=tail),default=Q(1))
    return lo,hi


if __name__=="__main__":
    f=two_step_chain_sq(Q(1,16),2,Q(17,16),Q(1,8),Q(3,8))
    print("exact squares of successive true Euclidean scale ratios:",*f)
    print("threshold case with rho^2=1/18:",threshold_case_sq(Q(1,18),2,Q(1,8),Q(3,8)))
    print('internal Euclidean gap square at rho=13/20:',phase_gap_bracket_sq(Q(169,400),20))
