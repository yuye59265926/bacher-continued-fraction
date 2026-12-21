"""A378: compressed exact certificates for two-row planar bottleneck strips.

All physical coordinates use the ordinary Euclidean metric. setup accepts
rational h, D with rational critical radius sqrt(h*h+D*D)/3.
"""
from fractions import Fraction as F
from math import isqrt


def ceil(a):
    return -((-a.numerator)//a.denominator)


def setup(h,D):
    h,D=F(h),F(D)
    r2=(h*h+D*D)/9
    u,v=isqrt(r2.numerator),isqrt(r2.denominator)
    if u*u!=r2.numerator or v*v!=r2.denominator:
        raise ValueError("the exact-code interface needs rational critical radius")
    r=F(u,v)
    if not 0<h<r or D<=0:
        raise ValueError("need 0<h<critical radius and positive row gap")
    m=ceil(h/(3*(r-h))); g=2*m; d=g+1
    s=2*h/3-(g-2)*(r-h)
    assert s>0
    delta=min(r/16,h*h/(128*r),s*s/(128*r),s/(4*g))
    assert delta>0
    c=dict(h=h,D=D,r=r,delta=delta,g=g,d=d,m=m,period=2*d,
           density=F(m+1,d),S=s)
    assert verify_constants(c)
    return c


def verify_constants(c):
    """Check all squared inequalities for the whole robust radius window."""
    h,D,r,delta,g,m,d,T,rho,S=(c[k] for k in ("h","D","r","delta","g","m","d","period","density","S"))
    if not (0<h<r and D>0 and delta>0 and g>=2 and g==2*m and d==g+1
            and T==2*d and rho==F(m+1,d)
            and h*h+D*D==9*r*r and h+2*h/(3*g)<=r
            and S==2*h/3-(g-2)*(r-h) and 2*(r+delta)<D):
        return False
    E4=12*(2*r*delta+delta*delta)
    a=S-(g-2)*delta
    return a>0 and E4<a*a and E4<(2*h/3)**2


def rational_family(bits):
    """Two phases, standard rational planar input, optimal period Theta(2**bits)."""
    if bits<5:
        raise ValueError("family uses bits >= 5")
    t=F(isqrt(1 << (2*bits-1))+2,1 << bits)
    return setup(3*(1-t*t)/(1+t*t), 6*t/(1+t*t))


def is_retained(c,i):
    k=i%c["d"]
    return k==0 or k%2==1


def leaf(c,i):
    return (c["h"]*i,c["D"]*F(1 if i%2 else -1,2))


def parent(c,i):
    """Physical parent, queried without materializing the period."""
    h,D,g,d=(c[k] for k in ("h","D","g","d"))
    k=i%d
    if k==0:
        return i*h+h/3,D*F(1 if i%2 else -1,6)
    parity=(i-k+1)%2
    return i*h-h/3+F(2*(k-1),3*g)*h,D*F(1 if parity else -1,6)


def sqdist(x,y):
    return sum((a-b)**2 for a,b in zip(x,y))


def check_window(c,start,length):
    """Finite genuine path inside the compressed witness; no optimization."""
    if length<1:
        raise ValueError("positive length required")
    for i in range(start,start+length):
        assert sqdist(parent(c,i),parent(c,i+1))<=c["r"]**2
        if is_retained(c,i):
            assert sqdist(parent(c,i),leaf(c,i))<=c["r"]**2
    return sum(is_retained(c,i) for i in range(start,start+length))


def word_defect(c,flags):
    """Certificate for short pair motifs, or the exceptional length of a word.

    Assumes an actual radius in the certified window. Passing the word test
    is necessary, not sufficient for geometric realization.
    """
    w=tuple(bool(x) for x in flags); n=len(w); g0,d,rho=(c[k] for k in ("g","d","density"))
    starts=[i for i in range(n-1) if w[i] and w[i+1]]
    if not starts:
        bad=n
    else:
        bad=starts[0]+n-starts[-1]
        for a,b in zip(starts,starts[1:]):
            g=b-a-1
            if g==0 or (g%2==0 and g<g0):
                return dict(violation=(a,b,g))
            block=w[a:b]
            if g!=g0 or sum(block)!=c["m"]+1:
                bad+=len(block)
    upper=rho*n+F(3,2)-F(bad,d*(d+2))
    assert sum(w)<=upper
    return dict(bad=bad, upper=upper, retained=sum(w))
