"""Explicit rational modulus for noninteger p, unit p-th moment (Euclidean).

The sharpness of the reported power is not claimed. This tool implements
the elementary TV filter bound, logically separate from the stronger
asymptotic power bound obtained by compact Fourier cutoffs.
"""
from fractions import Fraction as F
from math import comb,isqrt


def _parameters(p,d):
    p=F(p)
    if p<1 or p.denominator==1 or not isinstance(d,int) or d<2:
        raise ValueError("need noninteger p>=1 and integer d>=2")
    return p,d


def dimension(l,d):
    if l<0 or d<2:
        raise ValueError("need l>=0,d>=2")
    return comb(d+l-1,l)-(comb(d+l-3,l-2) if l>=2 else 0)


def filter_bounds(p,d,L,h):
    """TV norms of inverse filters for a radius-h radial smoothing."""
    p,d=_parameters(p,d)
    h=F(h)
    if not isinstance(L,int) or L<0 or h<=0:
        raise ValueError("need integer L>=0 and h>0")
    k=d//2  # ceil((d-1)/2)
    inv=[]
    for parity in (0,1):
        q=p+parity
        u=q/2
        M=(u.numerator+u.denominator-1)//u.denominator
        val=F(4*d*(2*d)**M)
        for j in range(k):
            val*=1+F(k+1)/(h*(q+1+2*j))
        inv.append(val)
    out=[]
    for l in range(L+1):
        val=inv[l%2]
        if l>=2:
            val=out[l-2]*(1+F(2*(l-2)+d)/abs(p-(l-2)))
        out.append(val)
    return tuple(out)


def sqrt_upper(x,places=12):
    """Return rational upper bound on sqrt(x), absolute error <=10^-places."""
    x=F(x)
    if x<0 or not isinstance(places,int) or places<0:
        raise ValueError("need x>=0 and integer places>=0")
    P=10**places
    S=x.numerator*P*P
    m=isqrt(S//x.denominator)
    if m*m*x.denominator<S:
        m+=1
    return F(m,P)


def budget(p,d,eps,L,h=None,*,places=12):
    """Tuple (chosen h, lifted BL bound, certified upper bound on W_p^p).

    Inputs use Euclidean norm with p-th moments <=1 and Euclidean-unit
    scalar probes. eps bounds worst-direction W_p. The numerical output
    is exact rational, including rounding the angular approximation upward.
    """
    p,d=_parameters(p,d)
    eps=F(eps)
    if eps<0 or not isinstance(L,int) or L<0:
        raise ValueError("need eps>=0 and integer L>=0")
    h=F(1,max(1,isqrt(L+1))) if h is None else F(h)
    bounds=filter_bounds(p,d,L,h)
    ang=sqrt_upper(F(2*(d-1),L+d-1),places)
    A=sum(dimension(l,d)*v for l,v in enumerate(bounds))
    lifted=min(F(1),2*h+2*ang+2*(p+1)*eps*A)
    pceil=(p.numerator+p.denominator-1)//p.denominator
    return h,lifted,min(F(2**pceil),2**(pceil-1)*(p+2)*lifted)


def best_budget(p,d,eps,degrees,*,places=12):
    """Select the best certified output from a given list of angular cutoffs."""
    cand=[(L,*budget(p,d,eps,L,places=places)) for L in degrees]
    if not cand:
        raise ValueError("provide at least one cutoff")
    return min(cand,key=lambda x:(x[-1],x[-2],x[0]))


def multiplier_zero_integer(p,l):
    """True for the real integer endpoint and this missing harmonic mode."""
    p=F(p)
    return p.denominator==1 and l-p>=2 and (l-int(p))%2==0
