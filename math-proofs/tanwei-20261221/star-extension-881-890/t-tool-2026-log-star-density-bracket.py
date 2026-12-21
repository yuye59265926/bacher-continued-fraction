"""A412: diffusive-size log-radius stars, finite bounds and leading coefficient.

The theorem gives real arithmetic inequalities. Routines use binary floats
for reproduction and estimates, not outward-rounded interval certificates.
Xs are log arm lengths; square multipliers (not multipliers) are returned.
No packages beyond the Python standard library.
"""
from bisect import bisect_left, bisect_right
from math import exp, expm1, fsum, log, sinh, sqrt

KAPPA=log(1+sqrt(2))

def leading_coefficient(rho):
    """N**(2/3)(2-Q) limit for maximal ACCESSIBLE log-density rho."""
    if rho<=0: raise ValueError("positive accessible density required")
    return (3/5)*(3/rho)**(2/3)

def patch(xs,center,local_density,physical=True):
    """Lower bound on Q (physical=True) or on the artificial pair cap W.
    xs is nondecreasing and nonempty. The physical branch collapses *all
    other* leaves at the Euclidean support centroid, so checks smallest arm.
    Returns (q_lower, scaled_deficit, patch_count) or None on gate failure.
    """
    if not xs or local_density<=0:
        return None
    N=len(xs);h=N**(-1/3)
    R=(3/local_density)**(1/3);span=R*h
    lo=bisect_right(xs,center-span);hi=bisect_left(xs,center+span)
    if hi<=lo:
        return None
    if physical and xs[hi-1]>xs[0]+KAPPA:
        return None
    ys=[(xs[i]-center)/h for i in range(lo,hi)]
    values=[max(0.,R*R-y*y) for y in ys]
    S=fsum(values)
    if S<=0:
        return None
    u=[w/S for w in values]
    p=fsum(v*expm1(h*y) for v,y in zip(u,ys))
    m=fsum(v*expm1(-h*y) for v,y in zip(u,ys))
    dT=fsum(4*v*sinh(h*y/2)**2 for v,y in zip(u,ys))+p*m
    e=(dT+2*fsum(v*v for v in u))/(1+dT)
    return 2-e,e/(h*h),hi-lo

def center_cap(xs,q_lower,physical=True):
    """For relevant actual duals q>=q_lower>1, an upper bound on their log mean.
    For W omit the physical outside-point inequality.
    """
    if not xs or not 1<q_lower<=2:
        raise ValueError("positive q_lower>1 required")
    if not physical:
        return xs[-1]
    v=1/(q_lower-1)-1
    g=1+.5*exp(xs[-1]-xs[0])*v
    ratio=(1+sqrt(1+(q_lower-1)*g))/(q_lower-1)
    return min(xs[-1],xs[0]+log(ratio))

def upper_from_cdf(xs,q_lower,cdf_error,density_prefix_bound,rho_guess,physical=True):
    """Upper bound on Q or W given finite input guarantees.
    density_prefix_bound(t) bounds the reference density over (-inf,t].
    cdf_error is a genuine global CDF sup-error upper bound; rho_guess is
    merely a tuning knob. For Q, q_lower must be realizable downstairs.
    For W, use a pointwise weight lower bound and physical=False.
    """
    if cdf_error<0 or rho_guess<=0:
        raise ValueError("bad CDF bound or knob")
    N=len(xs);h=N**(-1/3)
    zmax=center_cap(xs,q_lower,physical)
    tau=(3/rho_guess)**(2/3)
    R=sqrt(tau)
    rho=density_prefix_bound(zmax+R*h)
    if rho<0:
        raise ValueError("negative density bound")
    E=tau*h*h-(2/15)*rho*tau**2.5*N*h**5-(1/4)*cdf_error*tau*tau*N*h**4
    q=max(q_lower,(2+E)/(1+E)) if E>0 else 2.
    return q,(2-q)/(h*h),zmax

def increasing_quantiles(n,extra=None):
    """Exact reference family, displayed via floats: rho(x)=(1+x)/4 on [0,2].
    Optional single extra log arm shifts empirical CDF by at most 1/(n+1).
    """
    if n<=0:
        raise ValueError("positive sample size required")
    x=[sqrt(1+8*(i+.5)/n)-1 for i in range(n)]
    e=0.5/n
    if extra is not None:
        x.insert(bisect_left(x,extra),extra)
        e+=1/(n+1)
    return x,e

def increasing_density(x):
    return (1+x)/4 if 0<=x<=2 else 0.

def increasing_prefix(x):
    return (1+min(2.,x))/4 if x>=0 else 0.

def increasing_demo(n,extra=None,physical=True):
    """Illustrate the theorem using a moving patch just inside the cutoff."""
    xs,d=increasing_quantiles(n,extra)
    b=min(2.,(min(0.,extra) if extra is not None else 0.)+KAPPA) if physical else 2.
    rho=increasing_density(b)
    if rho<=0: raise ValueError("no positive-length accessible interval in demo")
    h=len(xs)**(-1/3);t=b-1.05*(3/rho)**(1/3)*h
    for _ in range(20):
        ret=patch(xs,t,increasing_density(t),physical)
        if ret is not None:
            break
        t-=.1*(3/rho)**(1/3)*h
    else:
        raise ValueError("no patch found; increase n")
    low,upper_gap,m=ret
    high,lower_gap,zmax=upper_from_cdf(xs,low,d,increasing_prefix,rho,physical)
    return (lower_gap,upper_gap,leading_coefficient(rho),m,zmax)
