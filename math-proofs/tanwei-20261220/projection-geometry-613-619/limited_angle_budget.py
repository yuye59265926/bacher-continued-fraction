"""A140 exact limited-angle Fourier budgets and finite projection pencils.

The output is a bound, not a numerical analytic continuation. Geometry, support
in the unit ball, total variation, and the observation error are caller data.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial


def interpolation_factor(degree,source_radius,target_radius):
    """Lagrange growth bound from a centered real interval to a larger one."""
    n=degree
    a,b=F(source_radius),F(target_radius)
    if not isinstance(n,int) or n<0 or not (0<a<=b):
        raise ValueError("invalid polynomial degree or interval")
    return (3*(1+b/a))**n


def fourier_budget(radius,degree,visible_ratio,observation_error,
                   total_variation=2,pencil_codimension=0):
    """Uniform Fourier error upper on B_R for a signed measure in B_1.

    visible_ratio is the radius (relative to R) of an observed ball within B_R.
    For finite-pencil mode it instead denotes the ball inside the continuous
    pencil patch whose (n+1)^s tensor interpolation nodes were observed.
    """
    R,rho,delta,V=map(F,(radius,visible_ratio,observation_error,total_variation))
    n,s=degree,pencil_codimension
    if not isinstance(s,int) or s<0 or not (R>0 and 0<rho<=1 and delta>=0 and V>=0):
        raise ValueError("invalid frequency, geometry, or error/variation")
    mult=interpolation_factor(n,rho,2)*6**(s*n)
    rem=V*R**(n+1)/factorial(n+1)
    return min(V,mult*(R*delta+rem)+rem)


def dyadic_design(noise_power,visible_ratio,pencil_codimension=0):
    """Given error<=2^-noise_power, return degree, cutoff radius, view count.

    Count is None in cap continuum mode, or (degree+1)^s in pencil mode.
    Small exponents can give no useful resolution: the returned radius is
    only to be used with the same certified geometry in fourier_budget.
    """
    f,s=noise_power,pencil_codimension
    rho=F(visible_ratio)
    if not isinstance(f,int) or f<0 or not isinstance(s,int) or s<0 or not 0<rho<=1:
        raise ValueError("invalid dyadic noise exponent or geometry")
    G=3*(1+2/rho)*6**s
    k=max(1,G.numerator.bit_length()-G.denominator.bit_length())
    if F(1 << k)<G:
        k+=1
    n=f//(2*k)
    R=F(n+1)/(12*G)
    return n,R,(n+1)**s if s else None


def pencil_grid(codimension,degree,halfwidth):
    """Return an iterator of offsets for E_t=U+span(e_k+t).

    All offsets are exact rational; number of views is (degree+1)^s.
    For large dimensions/degrees, compute the count without iterating.
    """
    s,n,tau=codimension,degree,F(halfwidth)
    if not isinstance(s,int) or s<1 or not isinstance(n,int) or n<0 or not 0<tau<=F(1,4*s):
        raise ValueError("invalid pencil parameters")
    nodes=[-tau+2*tau*F(j,n) for j in range(n+1)] if n else [F(0)]
    return product(nodes,repeat=s)
