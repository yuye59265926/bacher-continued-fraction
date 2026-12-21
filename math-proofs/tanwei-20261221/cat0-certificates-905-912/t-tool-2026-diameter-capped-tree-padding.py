"""A428: diameter-normalized two-parameter padding for finite tree metrics.

Standard library. Diameter is 2R; c=a/R and b=off-diagonal constant/R**2
in d**2+2*a*d+constant. Bounds are over the entire tree class, not a
solver of the actual threshold of one tree. For the latter use its Gram
form. Useful exact subroutines for radius-pair and two-atom compression.
"""
from fractions import Fraction as F


def count_star(m,c):
    c=F(c)
    if m<2 or c<0:
        raise ValueError("m>=2 and c>=0")
    a=F(m,2)+c+1
    j=a.numerator//a.denominator
    return max(F(0),*(2*(p-2*(c+1))*(m-p)/m
                      for p in {max(1,min(m-1,j+i)) for i in (0,1)}))


def anchored_threshold(p,q,c):
    """Exact normalized directional threshold with denominator sum(w^2)+1/q.

    One true anchor; p positive weights of total one; q is a denominator
    parameter, not q summands in the opposite geometric measure.
    """
    c=F(c)
    if p<1 or q<1 or c<0:
        raise ValueError("p,q>=1 and c>=0")
    return max(F(0),2*(p-2-2*c)*q/(p+q))


def pair_squared_comparison(x,y,L,M,c,b,gamma=0):
    """For observed effective lengths x,y >=0, x+y<=2; L>=x,M>=y.
    
    Gives a rational certificate of
      (2*x*y-gamma)_+ / (2*sqrt(F(L)*F(M))) <=
      (2-gamma)_+ / (2*(1+2*c+b)), F(t)=t*t+2*c*t+b.
    Gamma is the nonnegative pair discount; b is the diagonal magnitude
    shift here, NOT necessarily the pad in the original distance table.
    The squared inequality also makes sense if a denominator is zero.
    """
    x,y,L,M,c,b,gamma = map(F,(x,y,L,M,c,b,gamma))
    if min(x,y,c,b,gamma)<0 or x+y>2 or L<x or M<y:
        raise ValueError("effective lengths outside their proved box")
    def f(t):
        return t*t+2*c*t+b
    return ((max(F(0),2*x*y-gamma)*(1+2*c+b))**2,
            max(F(0),2-gamma)**2*f(L)*f(M))


def compressed_squared_cross(L,t,h,beta):
    """For opposite atom measure (1-beta)delta_u+beta delta_v.
    
    L=d(u,v); t is projection of x on that segment from u; h off-segment
    distance. Returns (cross squared expectation, barycentric mean-square
    part, nonnegative slack, projection-location of the barycenter).
    """
    L,t,h,beta=map(F,(L,t,h,beta))
    if not (0<=t<=L and 0<=h and 0<=beta<=1):
        raise ValueError("invalid segment coordinates or weights")
    a=1-beta
    o=beta*L
    true=a*(h+t)**2+beta*(h+L-t)**2
    mean=(h+abs(t-o))**2+a*beta*L*L
    slack=4*h*min(a*t,beta*(L-t))
    return true,mean,slack,o


def balanced_three_square_cap(alpha,beta):
    """Rational cap on Q for a (3+,3-) witness, each side total one.
    
    alpha and beta are the groups' mean radial depths from a diameter
    midpoint, normalized to R=1. This is a cap on the unpadded Q; it is not
    an exact extremum or a bound on other sign counts.
    """
    alpha,beta=map(F,(alpha,beta))
    if not 0<=alpha<=1 or not 0<=beta<=1:
        raise ValueError("radial means must be in [0,1]")
    def P(r):
        return r*(1-r)*(1-r/2)
    return F(2,3)*(alpha-beta)**2+2*(P(alpha)+P(beta))


def _mixed_enough(m,H):
    # H>=lambda_(m-1); exact test on the positive branch of the quadratic.
    k=m-1
    return H>=0 and H*H-(k-3)*H-2*(k-2)>=0


def _mixed_need_upper(m,c,bits):
    H=1+2*c
    if _mixed_enough(m,H):
        return F(0)
    lo,hi=F(0),F(m-2)-H
    for _ in range(bits):
        mid=(lo+hi)/2
        if _mixed_enough(m,H+mid):
            hi=mid
        else:
            lo=mid
    return hi


def frontier(m,c,bits=48):
    """Exact rational lower/upper on B_m(c); alpha rounded up when necessary."""
    c=F(c)
    if m<2 or c<0 or bits<1:
        raise ValueError("m>=2, c>=0, and bits>=1 required")
    lower=count_star(m,c)
    s=(m-3)/F(2)
    if m<=5 or c>=s or c==0:
        return lower,lower
    # Any non-full support (or single-sign-anchor direction) is covered
    # by the same sufficient conditions; mixed spectral term depends
    # monotonically on total support.
    U=2*F((m*m)//4,m)/(c+2)
    upper=min(max(lower,U),max(anchored_threshold(m-1,1,c),
                                  _mixed_need_upper(m,c,bits)))
    if _mixed_enough(m,1+2*c+lower):
        # L_m >= anchored_threshold(m-1,1,c) always.
        return lower,lower
    return lower,upper
