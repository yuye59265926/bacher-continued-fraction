"""A414: moving positive cutoff in log-radius CAT(0) stars (#891).
Floats visualize exact real formulas; this is not outward-rounded certification.
N denotes number of regular arms, not counting the shortest outlier.
"""
from bisect import bisect_left,bisect_right
from math import exp,expm1,fsum,log,sinh,sqrt

KAPPA=log(1+sqrt(2))

def band_coefficient(beta,rho):
    """Exact-real formula for the N**(2/3) coefficient at a nonzero scaled band."""
    if beta<=0 or rho<=0:
        raise ValueError("positive normalized band and edge density required")
    R=(3/rho)**(1/3)
    if beta>=2*R:
        return (3/5)*R*R
    return 2/(rho*beta)+beta*beta/12-rho*beta**5/1440

def band_tau(N,r,rho):
    if min(N,r,rho)<=0: raise ValueError("positive inputs")
    R=(3/(N*rho))**(1/3)
    return R*R if r>=2*R else 4/(N*rho*r)+r*r/12

def profile_deficit(logs,c,tau):
    """Returns a lower witness Q=2-e for the window if it clears physical cutoff."""
    weights=[max(0.,tau-(y-c)**2) for y in logs]
    S=fsum(weights)
    if S<=0:return None
    u=[w/S for w in weights]
    dp=fsum(w*expm1(y-c) for w,y in zip(u,logs))
    dm=fsum(w*expm1(c-y) for w,y in zip(u,logs))
    D=fsum(4*w*sinh((y-c)/2)**2 for w,y in zip(u,logs))+dp*dm
    return (D+2*fsum(w*w for w in u))/(1+D)

def prefix_lower(logs,b,rho):
    """Sorted regular logs in [0,H]. Returns (q_lower, regular subset count)."""
    if not logs or logs[0]<0 or rho<=0 or b<=0:
        raise ValueError("invalid inputs")
    delta=log(b)+KAPPA
    if delta<=0:return None
    eps=1.0e-14
    c=delta/2;tau=band_tau(len(logs),delta,rho)
    lo=max(0.,c-sqrt(tau));hi=min(delta-eps,c+sqrt(tau))
    a,j=bisect_left(logs,lo),bisect_right(logs,hi)
    e=profile_deficit(logs[a:j],c,tau)
    return None if e is None else (2-e,j-a)

def tail_mass_bound(qlo,b,H,r):
    """Upper bound on regular active normalized weight above r.
    Requires q_X>=qlo>1 and original sharp witness supported on regular arms.
    The relevant graph cut holds when qlo>(1+b)^2/(1+b*b), b<1.
    """
    if not (0<b<1 and 1<qlo<2 and H>=0 and r>=0):
        raise ValueError("outside intended domain")
    if qlo<=(1+b)**2/(1+b*b):
        return 1.
    if r>H:return 0.
    F=(qlo-1)*exp(r)-2*b-b*b*exp(-r)
    if F<=0:return 1.
    e=2-qlo
    return e/(e+exp(-H)*F)

def local_energy(N,r,rho,cdf_eps):
    """Continuous-reference lower bound on physical squared kernel energy."""
    if cdf_eps<0: raise ValueError("negative CDF bound")
    tau=band_tau(N,r,rho)
    d=min(r/2,sqrt(tau))
    integral=2*(tau*tau*d-2*tau*d**3/3+d**5/5)
    return max(0.,tau-N*rho*integral/8-N*cdf_eps*tau*tau/4)

def finite_upper(N,qlo,b,H,r,rho,cdf_eps):
    """Return finite q upper estimate via window at r and true reference bounds.
    rho must bound the comparison density on [0,r], cdf_eps a global CDF bound.
    """
    p=1-tail_mass_bound(qlo,b,H,r)
    L=p*p*local_energy(N,r,rho,cdf_eps)
    return max(qlo,(2+L)/(1+L))

def uniform_demo(N,delta,rho=1.):
    """Mid-quantile regular logs of uniform density rho on [0,1/rho].
    The tool evaluates only its O(N min(delta,N**(-1/3))) sampled window.
    """
    if not 0<delta<min(KAPPA,1/rho):
        raise ValueError("demo requires positive small shift")
    h=N**(-1/3); b=exp(delta-KAPPA)
    c=delta/2;tau=band_tau(N,delta,rho)
    lo=max(0.,c-sqrt(tau));hi=min(delta-1.e-14,c+sqrt(tau))
    start=max(0,int(lo*rho*N-.5))
    end=min(N,int(hi*rho*N-.5)+2)
    win=[(i+.5)/(N*rho) for i in range(start,end) if lo<=(i+.5)/(N*rho)<=hi]
    e=profile_deficit(win,c,tau)
    if e is None:
        return None
    qlo=2-e
    if qlo<=1: return None
    r=delta+sqrt(e*min(delta,h))
    assert r<1/rho
    qhi=finite_upper(N,qlo,b,1/rho,r,rho,.5/N)
    return ((2-qhi)/h**2,e/h**2,band_coefficient(delta/h,rho),len(win))
