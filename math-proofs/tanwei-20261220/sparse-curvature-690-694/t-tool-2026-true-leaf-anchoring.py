"""A214: true-leaf anchoring and exact plateau counterexample data.
Stdlib Fractions. The exact sample evaluator uses the polygonal roof.
smooth_constants supplies the C-infinity variant's exact plateau geometry.
Neither merely matching two endpoint differences nor an untreated t-crossing
certifies equality of the full negative leaf.
"""
from fractions import Fraction as Q
from functools import cache

D=Q(1,8)
C=Q(3,8)


def crossing_mass(beta,cumulative,weight_t=1,weight_r=1):
    """Atom at H_r(x)=t in the clipped x-slice, for actual beta RIGHT."""
    b,n,w,v=map(Q,(beta,cumulative,weight_t,weight_r))
    if b<=0 or min(n,w,v)<0:
        raise ValueError("invalid true positive slope or mass")
    return b*n*w*v/6


def calibration(nlo,nhi,rlo,rhi,glo,ghi):
    """Given cumulative values, ratios and inverse slopes on the two plateaus."""
    nl,nh,rl,rh,gl,gh=map(Q,(nlo,nhi,rlo,rhi,glo,ghi))
    if not (0<nl<=nh and 0<rl<=rh and gl>gh>0):
        raise ValueError("invalid ordered plateau data")
    jump=(rl-rh)/(gl/nl-gh/nh)
    scale=rh-jump*gh/nh
    return scale,jump


@cache
def r(n):
    if n<1:
        raise ValueError("positive knot index required")
    return Q(1,3**n+12)


@cache
def b(n):
    return C if n==0 else D+Q(1,3**n+16)


@cache
def u(n):
    return Q(0) if n==0 else -1/r(n)


@cache
def slope(n):
    return (b(n-1)-b(n))/(u(n-1)-u(n))


@cache
def physical_bottom(n):
    return r(n)*b(n)


@cache
def top(n):
    return r(n)*C


@cache
def exclusive_point(n):
    if n<4:
        raise ValueError("counterexample starts at n=4")
    return (top(n+1)+physical_bottom(n-1))/2


@cache
def height_index(n,q):
    s=q/r(n)
    if not b(n)<=s<C:
        raise ValueError("not on this physical negative leaf")
    return next(j for j in range(1,n+1) if b(j)<=s<b(j-1))


@cache
def smooth_joint(n):
    return 2*slope(1) if n==0 else (slope(n)+slope(n+1))/2


@cache
def smooth_constants(n):
    ml,mh=smooth_joint(n),smooth_joint(n-1)
    theta=(slope(n)-ml)/(mh-ml)
    eps=min(Q(1,100),theta/2,(1-theta)/2)
    return ml,mh,1-theta,eps


@cache
def coefficients(n,smooth=False):
    B=Q(1,2**n); R=Q(1)+Q(1,2**(n//2)); Rnext=Q(1)+Q(1,2**((n+1)//2))
    low,hi=(smooth_joint(n),smooth_joint(0)) if smooth else (slope(n),slope(1))
    return calibration(B/2,B,Rnext,R,1/low,1/hi)


@cache
def base_cdf(n,q):
    if not physical_bottom(n)<=q<top(n):
        raise ValueError("height outside actual leaf")
    return Q(1,2**(n+int(q<exclusive_point(n))))


def polygon_read(n,q,t):
    """Two weighted x RIGHT derivatives, including division by 6."""
    beta=slope(height_index(n,q)); N=base_cdf(n,q); a,d=coefficients(n)
    w=Q(1,2**n)
    if q<t:
        return Q(0),Q(0)
    return crossing_mass(beta,N,1,w),crossing_mass(beta,a*N+d/beta,1,w/a)


if __name__=="__main__":
    n=5; a,d=coefficients(n)
    t=exclusive_point(n)
    old,new=polygon_read(n,t,t)
    print("positive overlap width",top(n+1)-physical_bottom(n))
    print("forbidden true-t crossing discrepancy",new-old,"equals",Q(1,2**n)*d/(6*a))
