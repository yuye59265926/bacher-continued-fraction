"""Near-integer critical-moment slicing: rational lower witness and cutoff.

Only standard-library Fractions plus A128 log_ray_tomography.py and
A129 noninteger_sliced.py. Large witness clouds are never forced.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt

from log_ray_tomography import angular_pair,pack,mix_rays
from noninteger_sliced import dimension,sqrt_upper


def near(k,p):
    p=F(p)
    if (not isinstance(k,int) or k<1 or p<1
        or not 0<abs(p-k)<=F(1,4)):
        raise ValueError("need integer k>=1 and 0<|p-k|<=1/4, p>=1")
    return p,abs(p-k)


def _regular(k,p):
    p=F(p)
    if p==k and isinstance(k,int) and k>=1:
        return p,F(0)
    return near(k,p)


def augmented_angles(k,d=2):
    """Half of a balanced k-design and half of four common reference rays."""
    if d<2:
        raise ValueError("need d>=2")
    V,W=angular_pair(k,d)
    S=[]
    for v in ((0,1),(F(1,2),1)):
        x=tuple(map(F,v))+(F(0),)*(d-2)
        S.extend([(x,F(1,8)),(tuple(-t for t in x),F(1,8))])
    return tuple(pack([(x,w/2) for x,w in T]+S) for T in (V,W))


def detuned_filters(k,p,d,L,h):
    """Return |p-k| times A129 filter norm with only the singular mode chain
    rescaled; the non-singular chain keeps its unweighted bound.
    
    This extends continuously to p=k. To bound a filter coefficient for
    p != k, divide entries at l>=k+2, l=k mod 2 by |p-k|.
    """
    p,eta=_regular(k,p)
    h=F(h)
    if not isinstance(d,int) or d<2 or not isinstance(L,int) or L<0 or h<=0:
        raise ValueError("need d>=2, L>=0, h>0")
    m=d//2
    base=[]
    # Use one constant throughout the slab, including when a ceiling flips.
    for b in (0,1):
        y=F(k+b,2)+F(1,8)
        up=(y.numerator+y.denominator-1)//y.denominator
        C=F(4*d*(2*d)**up)
        for j in range(m):
            C*=1+F(m+1)/(h*(p+b+1+2*j))
        base.append(C)
    arr=[]
    for l in range(L+1):
        u=l-2
        if l<2:
            arr.append(base[l])
        elif u==k:
            arr.append(arr[u]*(eta+2*k+d))
        else:
            arr.append(arr[u]*(1+F(2*u+d)/abs(p-u)))
    return tuple(arr)


def detuned_budget(k,p,d,rho,L,h=None,*,places=12):
    """rho = max-sliced error / |p-k| on the Euclidean unit moment class.
    
    Return (used h, uniform lifted BL bound, certified spatial W_p^p bound).
    p=k evaluates the continuous constant template, NOT an integer inversion.
    """
    p,eta=_regular(k,p)
    rho=F(rho)
    if rho<0 or not isinstance(L,int) or L<0:
        raise ValueError("need rho>=0 and integer L>=0")
    h=F(1,max(1,isqrt(L+1))) if h is None else F(h)
    arr=detuned_filters(k,p,d,L,h)
    C=sum(dimension(l,d)*v for l,v in enumerate(arr))
    rad=sqrt_upper(F(2*(d-1),L+d-1),places)
    B=min(F(1),2*h+2*rad+2*(p+1)*rho*C)
    Q=F(k)+F(1,4)
    up=(Q.numerator+Q.denominator-1)//Q.denominator
    return h,B,min(F(2**up),2**(up-1)*(p+2)*B)


@dataclass(frozen=True)
class WitnessPlan:
    k: int
    p: F
    n: int
    q_base: F
    q: F
    q_to_p: F
    levels: int
    proxy_mass_floor: F
    sliced_upper: F
    spatial_lower: F


def lower_plan(k,p):
    """Symbolic finite rational pair; sliced bound O(|p-k|), fixed space gap.
    
    N can be enormous near an integer. Read the guaranteed bounds without
    materializing the radius table, or use lower_clouds with a hard cap.
    """
    p,eta=near(k,p)
    K=k+1
    cost=4**(K-1)*(4+2*K)
    X=cost/eta**K
    n=max(2,(X.numerator+X.denominator-1)//X.denominator)
    w=1+F(1,p.denominator*n)
    floor=F(1,8*5**K)
    # Half-scaling normalizes Euclidean p-moment, so the max-norm proxy
    # upper bound is also a Euclidean unit-direction upper bound.
    return WitnessPlan(k,p,n,w,w**p.denominator,w**p.numerator,n*n,floor,
                       (4+2/floor)*eta,F(1,4*(k+2)))


def rational_radial(p,n,N=None):
    """Construct small positive rational tables; q=(1+1/(den(p)n))^den(p)."""
    p=F(p)
    if p<1 or not isinstance(n,int) or n<2:
        raise ValueError("need p>=1 and integer n>=2")
    N=n*n if N is None else N
    if not isinstance(N,int) or N<1:
        raise ValueError("N must be a positive integer")
    b=p.denominator
    base=1+F(1,b*n)
    q,Q=base**b,base**p.numerator
    R=[]
    x,y=F(1),F(1)
    for _ in range(N):
        x*=q;y*=Q
        R.append((x,F(1,N)/y))
    R.append((F(0),1-sum(w for x,w in R)))
    return pack(R)


def lower_clouds(plan,d=2,*,max_levels=10000):
    if plan.levels>max_levels:
        raise ValueError("witness too large for materialization; use symbolic plan")
    R=rational_radial(plan.p,plan.n,plan.levels)
    V,W=augmented_angles(plan.k,d)
    return tuple(pack((tuple(a/2 for a in x),w) for x,w in mix_rays(T,R))
                 for T in (V,W))
