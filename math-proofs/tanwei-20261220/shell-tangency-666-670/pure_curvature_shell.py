"""A190: exact shared-angle curvature-shell coefficients, given real geometric input."""
from fractions import Fraction as Q
from math import factorial,prod

def shared_angle_factor(m,k):
    if not isinstance(m,int) or not isinstance(k,int) or min(m,k)<1:
        raise ValueError("require positive angular and tangent dimensions")
    return Q(factorial(m)*factorial(k),factorial(m+k))

def radial_shell_weight(inner_slope,outer_slope,m):
    lo,hi=map(Q,(inner_slope,outer_slope))
    if not isinstance(m,int) or m<1 or not 0<=lo<=hi:
        raise ValueError("bad angular dimension or slopes")
    return (hi**m-lo**m)/m

def slope_stieltjes_jumps(right_slopes,m):
    """Atoms of a finite nondecreasing right slope function on [0,infty).

    Input (time,new_right_slope) changes in strict time order; missing
    starting value is zero. This does not discretize a continuous law.
    """
    prev_t=Q(-1)
    prev_s=Q(0)
    out=[]
    for t,sl in right_slopes:
        t,sl=map(Q,(t,sl))
        if t<0 or t<=prev_t or sl<prev_s:
            raise ValueError("require ordered time and nondecreasing slope")
        mass=radial_shell_weight(prev_s,sl,m)
        if mass:
            out.append((t,mass))
        prev_t,prev_s=t,sl
    return tuple(out)

def parallel_principal_curvatures(principal,offset):
    p=tuple(map(Q,principal))
    R=Q(offset)
    if R<0 or any(k<0 for k in p):
        raise ValueError("convex nonnegative data required")
    return tuple(k/(1+R*k) for k in p)

def ellipsoid_axis_curvatures(semiaxes,axis):
    A=tuple(map(Q,semiaxes))
    if len(A)<2 or min(A)<=0 or not 0<=axis<len(A):
        raise ValueError("bad ellipsoid data")
    return tuple(A[axis]/a**2 for j,a in enumerate(A) if j!=axis)

def outer_shell_density(inner_slope,outer_slope,principal,offset,k):
    """Multiplier of tangent mixed measure times shell surface area."""
    p=parallel_principal_curvatures(principal,offset)
    m=len(p)+1
    return shared_angle_factor(m,k)*radial_shell_weight(inner_slope,outer_slope,m)*prod(p)

if __name__=="__main__":
    principal=ellipsoid_axis_curvatures((1,2,3),0)
    assert principal==(Q(1,4),Q(1,9))
    assert outer_shell_density(Q(1,4),Q(3,4),principal,1,2)/2==Q(13,96000)
    print("A190 ellipsoid pure curvature minimal control: OK")
