"""Integer-order window cutoff and smooth log-shell witness certificates.

Rational arithmetic only. A129 noninteger_sliced.py supplies the exact
spherical dimensions and square-root rounding. L is a log radius, not a
number of support points. The lower profile has continuous radial density.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import comb,factorial,isqrt
from noninteger_sliced import dimension,sqrt_upper


def exp_neg_upper(x,order=20):
    x=F(x)
    if x<0 or not isinstance(order,int) or order<1:
        raise ValueError("need x>=0 and integer order>=1")
    term=F(1)
    total=term
    for j in range(1,order+1):
        term*=x/j
        total+=term
    return 1/total


@dataclass(frozen=True)
class LogProfile:
    p: int
    L: F
    normalizer: F
    positive_mass_upper: F
    tail_energy: F
    action_upper: F
    projection_upper_power: F


def beta_window_norm(p,L):
    """Integral_0^L [(1+s)(1+L-s)]^p ds exactly (p an integer)."""
    L=F(L)
    if not isinstance(p,int) or p<1 or L<0:
        raise ValueError("positive integer p and L>=0 required")
    # Substitute s=L*u, using positive terms of the beta integral.
    return sum(F(comb(p,i)*comb(p,j)*factorial(i)*factorial(j),
                 factorial(i+j+1))*L**(i+j+1)
               for i in range(p+1) for j in range(p+1))


def log_profile_bounds(p,L):
    """Certified one-dimensional smooth radial profile, with high tail cut at e^L.

    Check positive_mass_upper <= 1 before using the atom-at-zero
    completion. The projection bound is for any signed-power-balanced
    independent angular pair with each direction's scale <=1.
    """
    L=F(L)
    if not isinstance(p,int) or p<1 or L<2:
        raise ValueError("positive integer p and L>=2 required")
    a=p+1
    f0=(L+1)**p
    Z=beta_window_norm(p,L)+2*f0/a
    G=sum(F(comb(p,j)*factorial(j),p**(j+1)) for j in range(p+1))
    C0=p*G+F(a,a+p)
    pop=f0/Z*(1+G+F(1,a+p))
    tail=f0/(a*Z)
    inside=(2*C0)**p*((L+1)**(p+1)-1)/((p+1)*Z)
    outside=(a+2*C0)**p*f0/Z+F(a,a+p)**p*tail
    I=inside+outside
    return LogProfile(p,L,Z,pop,tail,I,2**p*3**(p-1)*(I+2*tail))


def integer_band_filters(p,d,L,h):
    """Returns tuples (critical, outward TV bound) for cutoff 0..L.
    
    A critical coefficient is inverted as a distributional first
    derivative of the radially smoothed true mode, not the mode itself.
    """
    h=F(h)
    if (not isinstance(p,int) or p<1 or not isinstance(d,int) or d<2
        or not isinstance(L,int) or L<0 or h<=0):
        raise ValueError("positive integer p, d>=2,L>=0,h>0 required")
    k=d//2
    c=F(k+2)/h
    inv=[]
    for u in (0,1):
        val=F(4*d*(2*d)**((p+u+1)//2))
        for j in range(k):
            val*=1+c/(p+u+1+2*j)
        inv.append(val)
    out=[]
    for l in range(L+1):
        if l<2:
            out.append((False,inv[l]))
        elif l-2==p:
            out.append((True,out[l-2][1]*(2*p+d+c)))
        else:
            flag,v=out[l-2]
            out.append((flag,v*(1+F(2*(l-2)+d,abs(p-l+2)))))
    return tuple(out)


def upper_band_budget(p,d,epsilon,log_radius,T,L,h=None,*,places=12):
    """Tuple (h, lifted BL upper, spatial W_p^p upper).

    log_radius >= log true support radius (radius >=1);
    T sets a small-radius cutoff at e^(-T). The p-th moment is <=1.
    """
    epsilon,U,T=map(F,(epsilon,log_radius,T))
    if not isinstance(p,int) or p<1 or not isinstance(d,int) or d<1 or not isinstance(L,int) or L<0:
        raise ValueError("integer p,d>=1 and L>=0 required")
    if min(epsilon,U,T)<0:
        raise ValueError("nonnegative epsilon, upper log radius and T required")
    h=F(1,max(1,isqrt(L+1))) if h is None else F(h)
    if not 0<h<=1:
        raise ValueError("need 0<h<=1")
    if d==1:
        return h,F(1),min(F(2)**p,epsilon**p)
    fil=integer_band_filters(p,d,L,h)
    C=sum(dimension(l,d)*v*(U+T+4 if crit else 2)
          for l,(crit,v) in enumerate(fil))
    B=min(F(1),2*h+2*sqrt_upper(F(2*(d-1),L+d-1),places)
          +2*exp_neg_upper(p*T)+2*(p+1)*epsilon*C)
    return h,B,min(F(2)**p,2**(p-1)*(p+2)*B)
