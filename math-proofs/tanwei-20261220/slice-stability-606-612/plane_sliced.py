"""Rational inverse bound from averaged two-plane Wasserstein distances.

All moments of the same order. Implements the positive-Beta inverse
certificate, not a numerical estimate of unknown projection distances.
Depends only on A129 for exact square-root rounding and harmonic dimensions.
"""
from fractions import Fraction as F
from math import isqrt

from noninteger_sliced import dimension,sqrt_upper


def _ceil(q):
    q=F(q)
    return (q.numerator+q.denominator-1)//q.denominator


def beta_integer_moments(d,N):
    """E (U_1^2+U_2^2)^j for j=0,...,N, U uniform on S^(d-1)."""
    if not isinstance(d,int) or d<2 or not isinstance(N,int) or N<0:
        raise ValueError("need integer d>=2 and N>=0")
    b=F(d-2,2)
    out=[F(1)]
    for j in range(1,N+1):
        out.append(out[-1]*j/(b+j))
    return tuple(out)


def plane_filters(p,d,L,h,*,places=12):
    """Certified TV bounds for radial inverse smoothing filters, by mode."""
    p,h=F(p),F(h)
    if p<1 or not isinstance(d,int) or d<3 or not isinstance(L,int) or L<0 or h<=0:
        raise ValueError("need p>=1, d>=3, integer L>=0, h>0")
    k=(d-1)//2  # ceil((d-2)/2)
    N=max(L,_ceil((p+L)/2))
    J=beta_integer_moments(d,N)
    out=[]
    for l in range(L+1):
        v=sqrt_upper(J[l],places)/J[_ceil((p+l)/2)]
        for j in range(k):
            v*=1+F(k+1)/(h*(p+l+2+2*j))
        out.append(v)
    return tuple(out)


def plane_budget(p,d,eps,L,h=None,*,places=12):
    """Tuple (h, lifted BL upper bound, W_p^p upper bound).
    
    eps is the Haar-average two-plane W_p (not its p-th power); a uniform
    upper bound on planes also works. Inputs: Euclidean p-moment <=1.
    """
    p,eps=F(p),F(eps)
    if p<1 or eps<0 or not isinstance(d,int) or d<2 or not isinstance(L,int) or L<0:
        raise ValueError("need p>=1,d>=2,epsilon>=0, integer L>=0")
    h=F(1,max(1,isqrt(L+1))) if h is None else F(h)
    if h<=0:
        raise ValueError("need h>0")
    K=_ceil(p)
    if d==2:
        y=eps**K if eps>=1 else eps**(p.numerator//p.denominator)
        return h,F(1),min(F(2**K),y)
    T=plane_filters(p,d,L,h,places=places)
    ang=sqrt_upper(F(2*(d-1),L+d-1),places)
    C=sum(dimension(l,d)*(p+1+l)*g for l,g in enumerate(T))
    B=min(F(1),2*h+2*ang+2*eps*C)
    return h,B,min(F(2**K),2**(K-1)*(p+2)*B)


def best_plane_budget(p,d,eps,degrees,*,places=12):
    """Choose best certified budget over provided angular cutoffs."""
    candidates=[(L,*plane_budget(p,d,eps,L,places=places)) for L in degrees]
    if not candidates:
        raise ValueError("need at least one candidate")
    return min(candidates,key=lambda z:(z[-1],z[-2],z[0]))
