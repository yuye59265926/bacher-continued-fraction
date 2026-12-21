"""Uniform (rho near 1 included) certified clock and true extension tests.

Standard library only. Fixed-point interval arithmetic avoids storing powers
of a rational ratio for H levels. All status decisions and clock enclosures
are rational; asymptotic expansions are not used as finite certificates.
"""
from fractions import Fraction as Q
from math import isqrt


def _down(x,bits):
    s=1<<bits
    return Q(x.numerator*s//x.denominator,s)


def _up(x,bits):
    return -_down(-x,bits)


def _sqrt_bounds(x,y,bits):
    s=1<<bits
    a=isqrt(x.numerator*s*s//x.denominator)
    b=isqrt(y.numerator*s*s//y.denominator)
    r=Q(b,s)
    return Q(a,s),r if r*r==y else Q(b+1,s)


def parameters(b,r):
    r=Q(r)
    if type(b) is not int or b<2 or r<1:raise ValueError("b>=2 and rho>=1 required")
    t=1-1/r;A=2-t;beta=(1-t)/A
    B=2*(b-1)*(r+1)**2/(b*r*r-1)
    F=2*(b-1)*(b+1/r)/((b-1/r)*(b-1/r**2))
    return t,A,beta,B,F


def _hstep(r,h):
    return r*h/(1+r*h)


def clock(r,H,bits=72):
    """Rigorous enclosure of sum a_k/sum_{j<=k} a_j, geometric a_k."""
    r=Q(r)
    if r<1 or type(H) is not int or H<1 or type(bits) is not int or bits<2:
        raise ValueError("rho>=1, positive depth and precision")
    t=1-1/r;p=q=Q(1);l=u=Q(0)
    for k in range(H):
        l+=p;u+=q
        if k+1<H:p,q=max(t,_down(_hstep(r,p),bits)),min(Q(1),_up(_hstep(r,q),bits))
    return l,u


def trial(b,r,H,lambda_sq,bits=72):
    """Proof status, plus the first proved negative root index if any."""
    r=Q(r);L=Q(lambda_sq);t,A,beta,B,F=parameters(b,r)
    if L<=0 or type(H) is not int or H<1 or type(bits) is not int or bits<2:
        raise ValueError("positive squared multiplier, depth and precision")
    hl=hu=Q(1);ql=qu=1/(b*r);g=B/A
    x=y=Q(0);unc=False
    for k in range(1,H+1):
        c=max(Q(0),g-F*(hu-t)*(1-ql))
        d=g-F*(hl-t)*(1-qu)
        low=((1-hl)*x+hl)**2-hu*d/L
        high=((1-hu)*y+hu)**2-hl*c/L
        if high<0:return "no",k
        unc |= low<0
        x,y=_sqrt_bounds(max(Q(0),low),high,bits)
        y=min(y,Q(1))  # exact physical reserve bound
        if k<H:
            hl,hu=max(t,_down(_hstep(r,hl),bits)),min(Q(1),_up(_hstep(r,hu),bits))
            ql,qu=_down(ql/(b*r),bits),_up(qu/(b*r),bits)
    return ("uncertain" if unc else "yes"),None


def bracket(b,r,H,width=Q(1,1<<22)):
    """A twin trial precision loop around a possible exact radical tie."""
    B=parameters(b,r)[3];w=Q(width)
    if type(H) is not int or H<1 or w<=0:raise ValueError("positive depth and width")
    l,u=Q(1),B
    while u-l>w:
        bits=48
        while True:
            todo=[((2*l+u)/3,""),((l+2*u)/3,"")]
            hits=[(v,trial(b,r,H,v,bits)[0]) for v,_ in todo]
            if any(z!="uncertain" for v,z in hits):break
            bits*=2
        for v,z in hits:
            if z=="yes":u=min(u,v)
            if z=="no":l=max(l,v)
    return l,u


def squared_gap_over_pi_sq(b,r,H,lam_sq_interval,bits=72):
    """Enclose (B-lambda_H^2)*clock^2 divided by its predicted coeff/pi^2."""
    t,A,beta,B,F=parameters(b,r)
    l,u=map(Q,lam_sq_interval)
    if not 0<=l<=u<=B:raise ValueError("bad optimum bracket")
    x,y=clock(r,H,bits)
    c=4*B*beta*beta
    return (B-u)*x*x/c,(B-l)*y*y/c
