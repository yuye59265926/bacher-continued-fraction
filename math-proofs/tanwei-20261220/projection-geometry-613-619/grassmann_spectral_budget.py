"""A139: sharp codimension/smoothness power and rational spectral budgets.

These routines do not estimate transport distances from samples. Spectral
norm budgets and density constants must be independently certified. Gaussian
fiber calculations are floating-point diagnostics, not interval bounds.
"""
from cmath import exp, sqrt as csqrt
from fractions import Fraction as F
from math import isfinite, pi


def sharp_power(codimension, smoothness=0):
    """Exact exponent (r+1)/(r+1+s/2), density-floor model, s>=1, r>=0."""
    s,r=codimension,F(smoothness)
    if not isinstance(s,int) or s<1 or r<0:
        raise ValueError("need integer positive codimension and r>=0")
    return (r+1)/(r+1+F(s,2))


def _binary(x):
    return F(1 << x) if x>=0 else F(1,1 << (-x))


def _floor_log2(x):
    if x<=0:
        raise ValueError("logs require a positive argument")
    k=x.numerator.bit_length()-x.denominator.bit_length()
    return k if _binary(k)<=x else k-1


def dyadic_spectral_upper(codimension,smoothness,negative_norm_squared,
                           positive_norm_squared):
    """Exact squared H^{-1} upper from two squared homogeneous Sobolev bounds.

    The negative datum is H^{-1-s/2}; the positive datum is H^r.
    Returns (rational split budget, exponent j of dyadic cutoff).
    Loosely choose cutoff 2^j near balance; j may be negative.
    This is separate from the density-dependent W2 prefactors.
    """
    s,r=codimension,F(smoothness)
    sharp_power(s,r)
    a,b=F(negative_norm_squared),F(positive_norm_squared)
    if a<0 or b<0:
        raise ValueError("squared norms must be nonnegative")
    if a==0 or b==0:
        return F(0),0
    q=r.denominator
    p=2*(r+1)*q
    assert p.denominator==1
    p=int(p)
    width=s*q+p
    j0=_floor_log2(b/a)//width
    v,j=min((a*_binary(s*q*j)+b*_binary(-p*j),j) for j in range(j0-2,j0+3))
    return v,q*j


def gaussian_fiber_amplitude(frequency, gaussian_rate, linear_terms):
    """Amplitude of a Gaussian chirp fiber, up to constant phase.

    Computes int exp(-a|y|^2/2+i*L*(|y|^2/2+terms dot y))dy.
    Merely a diagnostic for the compact-support Fresnel estimate.
    """
    L,a=float(frequency),float(gaussian_rate)
    b=tuple(map(float,linear_terms))
    if not (isfinite(L) and L>0 and isfinite(a) and a>0 and b and all(map(isfinite,b))):
        raise ValueError("finite positive frequency and rate, nonempty finite linear term")
    q=complex(a,-L)
    return csqrt(2*pi/q)**len(b)*exp(-(L*L)*sum(v*v for v in b)/(2*q))
