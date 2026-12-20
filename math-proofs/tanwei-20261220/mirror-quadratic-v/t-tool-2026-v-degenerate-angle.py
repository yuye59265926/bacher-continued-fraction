"""A246. Exact rational finite-angle certificate from a power density sandwich.

Use power_bracket(L, s, a_lo, a_hi, k, t, atoms). For a mirrored V with outward
dot k, the unknown/known named radial reference density must satisfy, globally,
a_lo*u**(s-1) <= f(u) <= a_hi*u**(s-1) and total integral 1. Inputs for masses,
radii, k,t and coefficients are rational (int, str, Fraction); s is a positive
integer. Atoms are the normalized contamination probability (sum 1).
Requires (a_hi/a_lo)*(1-k**s)<1. The result is a rigorous squared W2 interval,
not an estimate for a density that only satisfies the comparison locally.
"""
from fractions import Fraction as F

def Q(x):
    if isinstance(x,float):raise TypeError("use exact rational input")
    return F(x)

def logb(x,n=24):
    """Exact rational enclosure of ln(x) for rational x >= 1."""
    x=Q(x)
    if x<1 or n<1:raise ValueError("log enclosure needs x>=1 and n>=1")
    a=x.numerator.bit_length()-x.denominator.bit_length()
    if x<2**a:a-=1
    q=x/2**a
    def s(y):
        z=(y-1)/(y+1);v=z;result=F(0)
        for j in range(n):
            result+=2*v/(2*j+1);v*=z*z
        return result,result+2*v/((2*n+1)*(1-z*z))
    c,d=s(q);e,f=s(F(2))
    return c+a*e,d+a*f

def _uncapped(p,s,x,y):
    val=(y**(s+2)-x**(s+2))/(s+2)
    return p*p*val,p*val

def _capped(w,s,x,y):
    if s==2:l,h=logb(y/x)
    else:l=h=(y**(2-s)-x**(2-s))/(2-s)
    v=w*(y*y-x*x)/2
    return w*w*l,w*w*h,v

def _integrals(p,w,s,x,y,steps):
    """Bounds integral of min(w,pu^s)^2 u^(1-s) and of u*min(w,pu^s)."""
    if w==0:return (F(0),)*4
    if p*y**s<=w:
        a,b=_uncapped(p,s,x,y);return a,a,b,b
    if p*x**s>=w:
        a,b,c=_capped(w,s,x,y);return a,b,c,c
    l,r=x,y
    for _ in range(steps):
        z=(l+r)/2
        v=p*z**s
        if v==w:l=r=z;break
        if v<w:l=z
        else:r=z
    a,c=_uncapped(p,s,x,l)
    b,d,e=_capped(w,s,r,y)
    err=(r-l)*r**(s+1)
    return a+b,a+d+p*p*err,c+e,c+e+p*err

def power_bracket(L,s,a_lo,a_hi,k,t,atoms,steps=96):
    L,a_lo,a_hi,k,t=map(Q,(L,a_lo,a_hi,k,t))
    if isinstance(s,bool) or not isinstance(s,int) or s<1:
        raise ValueError("s must be a positive integer")
    if not (L>0 and 0<a_lo<=a_hi and 0<k<1 and 0<t<1):
        raise ValueError("require L>0, 0<a_lo<=a_hi, and 0<k,t<1")
    if not a_lo*L**s<=s<=a_hi*L**s:
        raise ValueError("density bounds cannot contain a probability density")
    if isinstance(steps,bool) or not isinstance(steps,int) or steps<1:
        raise ValueError("steps must be a positive integer")
    aa=tuple((Q(x),Q(w)) for x,w in atoms)
    if sum((w for x,w in aa),F(0))!=1 or any(not(0<=x<=L and w>0) for x,w in aa):
        raise ValueError("normalized atom probabilities must sum to 1 inside [0,L]")
    lam=(1-t)/2;h=t/lam;kap=(1-k**s)/s
    q=a_hi/a_lo*(1-k**s)
    if q>=1:raise ValueError("finite-angle tool requires (a_hi/a_lo)*(1-k**s)<1")
    edges=sorted({F(0),L}|{x for x,v in aa})
    out=[]
    for p in (a_lo*kap,a_hi*kap):
        slo=shi=mlo=mhi=F(0)
        for x,y in zip(edges,edges[1:]):
            w=h*sum((v for a,v in aa if a>x),F(0))
            a,b,c,d=_integrals(p,w,s,x,y,steps)
            slo+=a;shi+=b;mlo+=c;mhi+=d
        out.append((slo,shi,mlo,mhi))
    e2=h*sum((w*x*x for x,w in aa),F(0))
    scl=1 if s==1 else 1-q
    low=out[0][0]/a_hi+(1-k)*max(F(0),e2-2*out[1][3])
    high=out[1][1]/(a_lo*scl)+(1-k)*(e2-2*out[0][2])
    return {"lo":2*lam*low,"hi":2*lam*min(high,(1-k)*e2),
            "lower_integrals":out[0],"upper_integrals":out[1]}

if __name__=="__main__":
    s=3; h=F(3,2**24);k=1-F(1,64);t=h/(2+h)
    r=power_bracket(1,s,s,s,k,t,[(1,1)])
    print("Squared W2 bounds (float display only)", float(r["lo"]),float(r["hi"]))
