"""Certified depth threshold for the tree-extension bottleneck (#880).
Independent standard-library implementation using normalized rational
intervals; geometric coefficient tails are bounded once negligible.
"""
from fractions import Fraction as Q
from math import isqrt


def _sqrt(x,bits):
    s=1<<bits;k=isqrt(x.numerator*s*s//x.denominator);a=Q(k,s)
    return a,(a if a*a==x else Q(k+1,s))


def constants(b,rho=1):
    q=Q(rho)
    if type(b) is not int or b<2 or q<1:raise ValueError("require b>=2 and rho>=1")
    if q==1:return {"cap_sq":Q(8),"center":Q(1,2),"curvature":Q(2),
                    "gap_over_pi_sq":Q(8),"clock":"harmonic"}
    m=1-1/q**2;x=1/(q*m)
    D=2*(b-1)*(q+1)/((q-1)*(b-1/q**2))
    E=4*(b-1)/((q-1)*(b-1/q))
    B=D*m
    return {"cap_sq":B,"center":x,"curvature":m,"D":D,"E":E,
            "gap_over_pi_sq":4*B*x*x,"clock":"depth"}


def trial(b,rho,height,lam_sq,bits=80):
    """Interval decide survival through height. Return status/index/crossing.

    Crossing is the first index certified strictly above critical center,
    or None. "no" uses a strictly negative whole radicand enclosure.
    "uncertain" makes no feasibility or infeasibility claim.
    """
    rho=Q(rho);u=Q(lam_sq);C=constants(b,rho)
    if type(height) is not int or height<1 or u<=0 or type(bits) is not int or bits<2:
        raise ValueError("positive height, squared multiplier and precision")
    x=y=Q(0);cross=None;unc=False;tail=False
    small=Q(1,1<<(bits+12));bn=Q(1,b);p=Q(1)
    if rho>1:
        D,E=C["D"],C["E"];K=E/rho-D/(rho*rho)
    B=Q(2*(b+1),b-1)
    for k in range(1,height+1):
        if rho==1:
            # coefficient r_k^2/k^2
            z=Q(4,k)-B/(k*k)
            if not tail and B*bn<=small:tail=True
            a0,a1=(z,z+small/(k*k)) if tail else (z+B*bn/(k*k),)*2
            a,c=Q(k-1,k),Q(1,k)
            if not tail:bn/=b
        else:
            # coefficient r_k^2/a_k^2
            if not tail and p*(E+abs(K))<=small:tail=True
            a0,a1=(D-small,D) if tail else (D-E*p+K*bn*p*p,)*2
            a,c=1/rho,Q(1)
            if not tail:p/=rho;bn/=b
        l,h=(a*x+c)**2-a1/u,(a*y+c)**2-a0/u
        if h<0:return "no",k,cross
        if l<0:unc=True
        x,y=_sqrt(max(Q(0),l),bits)[0],_sqrt(h,bits)[1]
        if cross is None and x>C["center"]:cross=k
    return ("uncertain" if unc else "yes"),height,cross


def bracket(b,rho,height,width=Q(1,1<<29)):
    """Certified interval for the exact finite optimum *squared*."""
    B=constants(b,rho)["cap_sq"];width=Q(width)
    if type(height) is not int or height<1 or width<=0:raise ValueError("bad bracket input")
    l,u=Q(1),B # nontrivial isometric leaves force >=1
    while u-l>width:
        bits=48;hits=[]
        while not hits:
            for w in ((2*l+u)/3,(l+2*u)/3):
                c,_,_=trial(b,rho,height,w,bits)
                if c!="uncertain":hits.append((w,c))
            bits*=2
        for v,k in hits:
            if k=="yes":u=min(u,v)
            else:l=max(l,v)
    return l,u


def autonomous_failure(m,beta,start,delta,limit=100000,bits=90):
    """First failed step for unit-clock autonomous map, or None if unresolved."""
    m,beta,x,delta=map(Q,(m,beta,start,delta));y=x
    if not 0<m<=1 or beta<=0 or x<0 or delta<=0:raise ValueError("outside map domain")
    f=lambda z:z*z-m*(z-beta)**2-delta
    for k in range(1,limit+1):
        l,h=f(x),f(y)
        if h<0:return k
        if l<0:return None
        x,y=_sqrt(l,bits)[0],_sqrt(h,bits)[1]
    return None
