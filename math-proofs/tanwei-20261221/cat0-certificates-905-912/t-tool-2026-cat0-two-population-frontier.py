"""A431: exact structural decisions and rational enclosures for two populations.

A2,B2,C2 mean squared distances, with an ignored within entry for a
singleton. All worst correction functions use diameter-two units. Does not
treat arbitrary nonconstant blocks as constant. Standard library only.
"""
from fractions import Fraction as F
from math import isqrt


def realization(p,q,A2,B2,C2):
    """Return (star_1_radius_squared, star_2_radius_squared, line_gap_sq).

    Nonnegative line gap is necessary and sufficient for this true CAT(0)
    table. None means impossible. True distinct distances are required.
    """
    if min(p,q)<1:
        raise ValueError("both populations must be nonempty")
    A2,B2,C2=map(F,(A2,B2,C2))
    if C2<=0 or (p>1 and A2<=0) or (q>1 and B2<=0):
        raise ValueError("true distinct marks require positive distances")
    a=A2/4 if p>1 else F(0)
    b=B2/4 if q>1 else F(0)
    gap=C2-a-b
    return (a,b,gap) if gap>=0 else None


def sqrt_box(y,bits=55):
    y=F(y)
    if y<0 or bits<1:
        raise ValueError("nonnegative base and positive precision")
    n=y.numerator<<(2*bits)
    d=y.denominator
    i=isqrt(n//d)
    a=F(i,1<<bits)
    return (a,a) if i*i*d==n else (a,F(i+1,1<<bits))


def padding_for_table(p,q,A2,B2,C2,c,bits=55):
    """Enclose additive squared pad for this constant-block table.

    Does not assume CAT(0), which can be checked separately with realization.
    For two singleton populations arguments A2 and B2 are ignored.
    """
    if min(p,q)<1:
        raise ValueError("both populations must be nonempty")
    A2,B2,C2,c=map(F,(A2,B2,C2,c))
    if C2<=0 or c<0 or (p>1 and A2<=0) or (q>1 and B2<=0):
        raise ValueError("positive distances, nonnegative c")
    if p==1:
        A2=F(0)
    if q==1:
        B2=F(0)
    a,b=1-F(1,p),1-F(1,q)
    h=2-a-b
    xa,ya=sqrt_box(A2,bits)
    xb,yb=sqrt_box(B2,bits)
    xc,yc=sqrt_box(C2,bits)
    base=a*A2+b*B2-2*C2
    lo=(base+2*c*(a*xa+b*xb-2*yc))/h
    hi=(base+2*c*(a*ya+b*yb-2*xc))/h
    return max(F(0),lo),max(F(0),hi)


def _sign(x):
    return (x>0)-(x<0)


def _surd_sign(x,y):
    if not x:
        return _sign(y)
    if not y or _sign(x)==_sign(y):
        return _sign(x)
    return _sign(x*x-2*y*y)*_sign(x)


def worst_padding(m,c,bits=55):
    """Return (lower,upper,branch,u_interval) over all eligible m-point tables."""
    c=F(c)
    if m<4 or c<0 or bits<1:
        raise ValueError("m>=4, c>=0 and positive bits required")
    if m<=5:
        a=max(F(0),F(2,m)*(m-3-2*c))
        return a,a,"center-star",None
    p,q=m//2,m-m//2
    if m!=7 or _surd_sign(c-4,F(-3))<=0:
        lo,hi=padding_for_table(p,q,4,4,2,c,bits)
        return lo,hi,"equal-radii",(F(1),F(1))
    a,b=F(0),F(1)
    for _ in range(bits):
        x=(a+b)/2
        h=F(2,3)/x+1/(3*c)
        k=1/(1+x*x)-h*h
        if k==0:
            a=b=x
            break
        if k<0:
            a=x
        else:
            b=x
    sl=sqrt_box(1+a*a,bits)[0]
    sh=sqrt_box(1+b*b,bits)[1]
    def poly(u):
        return F(2,3)*u*u+1+4*c*(F(2,3)*u+F(3,4))
    lower=(poly(a)-4*c*sh)/F(7,12)
    upper=(poly(b)-4*c*sl)/F(7,12)
    return lower,upper,"unequal-radii",(a,b)


def _nth_box(value,n,bits):
    p=value.numerator << (n*bits)
    d=value.denominator
    a,b=0,1<<bits
    V=p//d
    while pow(b,n)<=V:
        b*=2
    while b-a>1:
        m=(b+a)//2
        if pow(m,n)<=V:
            a=m
        else:
            b=m
    x=F(a,1<<bits)
    return (x,x) if pow(a,n)*d==p else (x,F(b,1<<bits))


def power_test(m,t,bits=40):
    """Strict/equal/fail/unresolved for the worst CAT(0) two-block exponent."""
    t=F(t)
    if m<4 or t<0 or bits<1:
        raise ValueError("m>=4, t>=0 and positive precision")
    a,b=t.numerator,t.denominator
    if m<=5:
        check=F(2)**a-F(2*(m-1),m-2)**b
    elif m%2==0:
        k=m//2
        check=F(2)**a-F(k,k-1)**(2*b)
    else:
        if t>=1:
            return "fail"
        p,q=m//2,m-m//2
        n=2*b-a
        W=F(2)**(2*(a-b))
        l0,u0=_nth_box(W*F(p-1,p)**(2*b),n,bits)
        l1,u1=_nth_box(W*F(q-1,q)**(2*b),n,bits)
        if l0+l1>1:
            return "fail"
        if u0+u1<1:
            return "strict"
        if l0+l1==u0+u1==1:
            return "equal"
        return "unresolved"
    return "fail" if check>0 else "strict" if check<0 else "equal"


def power_window(m,denominator=2048,bits=40):
    """Enclose worst exponent by a certified grid interval.

    Avoid astronomically large rational denominators: the certificate
    computes integer powers proportional to the supplied denominator.
    """
    if m<4 or denominator<1 or bits<1:
        raise ValueError("use m>=4, a positive grid size and precision")
    a,b=0,2*denominator
    while b-a>1:
        j=(a+b)//2
        t=F(j,denominator)
        ans=power_test(m,t,bits)
        if ans=="unresolved":
            ans=power_test(m,t,2*bits)
        if ans=="strict":
            a=j
        elif ans=="fail":
            b=j
        elif ans=="equal":
            return t,t
        else:
            break
    return F(a,denominator),F(b,denominator)
