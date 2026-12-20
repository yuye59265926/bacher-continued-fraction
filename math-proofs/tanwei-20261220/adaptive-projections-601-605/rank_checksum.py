"""Dyadic rank checksum for W1 transport to a comonotone candidate.

Only first moments are needed for the scores. Tables are finite rational
(value,mass) pairs. Bound components are exact (offset, radicand) and
mean offset + sqrt(radicand), with no floating-point certification.
"""
from collections import defaultdict
from fractions import Fraction as F


def table(rows):
    m=defaultdict(F)
    for x,w in rows:
        x,w=F(x),F(w)
        if w<0:
            raise ValueError("negative mass")
        if w:
            m[x]+=w
    if sum(m.values())!=1:
        raise ValueError("unit total mass required")
    return tuple(sorted(m.items()))


def _beta(b):
    b=F(b)
    if not 1<=b<2:
        raise ValueError("beta must be in [1,2)")
    return b


def _band(u):
    """j for 2^(-j-1)<u<=2^(-j), 0<u<=1/2."""
    n,d=u.numerator,u.denominator
    j=d.bit_length()-n.bit_length()
    if n*(1 << j)>d:
        j-=1
    assert j>=1 and n*(1 << j)<=d<n*(1 << (j+1))
    return j


def rank_range(beta=1):
    b=_beta(beta)
    return b/(2*(2-b))


def rank_primitive(u,beta=1):
    """Exact integral from 0 to u of the centered increasing dyadic score."""
    u,b=F(u),_beta(beta)
    if not 0<=u<=1:
        raise ValueError("rank outside [0,1]")
    u=min(u,1-u)
    if not u:
        return F(0)
    j=_band(u)
    l=F(1,1<<(j+1))
    H=(b/2)**(j+1)/(2*(1-b/2))+b**j*(u-l)
    J=F(3,8)*(b/4)**(j+1)/(1-b/4)+b**j*(u*u-l*l)/2
    return u*H-J-rank_range(b)*u


def rank_score(rows,beta=1):
    """Integral psi_beta(u) Q(u) du; add a location constant at no cost."""
    b=_beta(beta)
    c=F(0)
    ans=F(0)
    for x,m in table(rows):
        ans+=x*(rank_primitive(c+m,b)-rank_primitive(c,b))
        c+=m
    return ans


def _w(weights,d):
    w=tuple(map(F,weights))
    if not w or len(w)!=d or min(w)<=0 or sum(w)!=1:
        raise ValueError("need positive convex weights")
    return w


def rank_deficit(marginals,sum_law,weights,beta=1):
    """Candidate minus observed rank score of the weighted-sum projection."""
    w=_w(weights,len(marginals))
    return sum(a*rank_score(T,beta) for a,T in zip(w,marginals))-rank_score(sum_law,beta)


def cdf_scale(rows,beta=1,*,window=None):
    """Integral 1/h_beta(F(t)) dt, over 0<F(t)<1, optionally in a window."""
    b=_beta(beta)
    T=table(rows)
    if window is not None:
        a,z=map(F,window)
        if a>z:
            raise ValueError("reversed window")
    u=F(0)
    ans=F(0)
    for (x,m),(y,_) in zip(T,T[1:]):
        u+=m
        length=y-x if window is None else max(F(0),min(y,z)-max(x,a))
        ans+=length/b**_band(min(u,1-u))
    return ans


def tail_excess(rows,radius,center=0):
    r,c=map(F,(radius,center))
    if r<0:
        raise ValueError("radius must be nonnegative")
    return sum(w*max(F(0),abs(x-c)-r) for x,w in table(rows))


def moment_scale_bound(M,p,beta,alpha_lower):
    """Valid scale upper from (E|X-center|^p)^(1/p) <= M.
    
    Exact rational alpha_lower <= log_2(beta) with p*alpha_lower>1
    (no logarithms or floating-point decisions).
    """
    M,p,a=map(F,(M,p,alpha_lower))
    b=_beta(beta)
    if (M<0 or p<=1 or not 0<a<1 or p*a<=1
        or b**a.denominator < 2**a.numerator):
        raise ValueError("need valid lower exponent a and pa>1")
    return 2*b*M*(1+1/(p*a-1))


def scale_bound_components(deficit,scales,columns,weights,*,beta=1,noise=0):
    """Use known upper bounds on TRUE scales. Returns offset + sqrt(rad)."""
    c=tuple(map(F,columns))
    w=_w(weights,len(c))
    T=tuple(map(F,scales))
    e=F(noise)
    b=_beta(beta)
    if len(T)!=len(c) or min(T)<0 or min(c)<0 or e<0:
        raise ValueError("need nonnegative scales, inverse-column norms, noise")
    D=max(F(0),F(deficit)+2*rank_range(b)*e)
    return sum(c)*e,4*b*D*sum(ci*ci*ti/wi for ci,ti,wi in zip(c,T,w))


def tail_bound_components(marginals,sum_law,columns,weights,radii,*,centers=None,
                          beta=1,noise=0):
    """Fully observable first-moment bound, no prescribed support radius.
    
    radii choose truncation windows (not support claims); reports within W1
    noise of the true tables. Returns (offset,radicand).
    """
    c=tuple(map(F,columns))
    w=_w(weights,len(c))
    r=tuple(map(F,radii))
    k=(F(0),)*len(c) if centers is None else tuple(map(F,centers))
    e=F(noise)
    b=_beta(beta)
    if len(marginals)!=len(c) or len(r)!=len(c) or len(k)!=len(c) or min(c)<0 or min(r)<0 or e<0:
        raise ValueError("dimension mismatch or negative bound parameter")
    D=max(F(0),rank_deficit(marginals,sum_law,w,b)+2*rank_range(b)*e)
    a=sum(ci*(3*e+2*tail_excess(T,ri,ki))
          for ci,T,ri,ki in zip(c,marginals,r,k))
    rad=8*D*sum(ci*ci*ri/wi for ci,ri,wi in zip(c,r,w))
    return a,rad


def component_leq(left,right):
    """Compare exact sums of a rational and a nonnegative square root."""
    a,r=map(F,left)
    b,s=map(F,right)
    if min(r,s)<0:
        raise ValueError("negative radicand")
    if a<=b:
        d=b-a
        z=r-s-d*d
        return z<=0 or z*z<=4*d*d*s
    d=a-b
    z=s-r-d*d
    return z>=0 and z*z>=4*d*d*r


def best_tail_bound(marginals,sum_law,columns,weights,*,centers=None,beta=1,noise=0):
    """Globally optimize cutoff radii for the stated certificate.

    Return (best_radii, offset, radicand). Uses a single sorted sweep of
    scalar breakpoints, not a Cartesian product of coordinate windows.
    """
    c=tuple(map(F,columns))
    w=_w(weights,len(c))
    k=(F(0),)*len(c) if centers is None else tuple(map(F,centers))
    e=F(noise)
    b=_beta(beta)
    if len(marginals)!=len(c) or len(k)!=len(c) or min(c)<0 or e<0:
        raise ValueError("dimension mismatch or negative bound parameter")
    T=[table(t) for t in marginals]
    D=max(F(0),rank_deficit(T,sum_law,w,b)+2*rank_range(b)*e)
    B=[8*D*ci*ci/wi for ci,wi in zip(c,w)]
    R=[]
    events=[]
    for i,(t,center,ci,bi) in enumerate(zip(T,k,c,B)):
        mass=defaultdict(F)
        for x,m in t:
            mass[abs(x-center)]+=m
        J=sorted(set(mass)|{F(0)})
        R.append(J[-1] if ci else F(0))
        if bi:
            S=F(0)
            for left,right in zip(reversed(J[:-1]),reversed(J[1:])):
                S+=mass[right]
                drop=right-left
                events.append((2*ci*S/bi,i,left,2*ci*drop*S,bi*drop))
    events.sort()
    offset=3*e*sum(c)
    rad=sum(bi*ri for bi,ri in zip(B,R))
    best=(offset,rad)
    best_j=0
    j=0
    while j<len(events):
        at=events[j][0]
        while j<len(events) and events[j][0]==at:
            _,_,_,da,db=events[j]
            offset+=da; rad-=db
            j+=1
        assert rad>=0
        if component_leq((offset,rad),best):
            best=(offset,rad)
            best_j=j
    for _,i,left,_,_ in events[:best_j]:
        R[i]=left
    return tuple(R),best[0],best[1]
