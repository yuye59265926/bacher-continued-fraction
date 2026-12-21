"""A358: exact two-inner-node local log-det inverse, incl. near-collinearity.
fit(delta, cosine) takes rational inputs, gives exact quadratic-field weights.
stable(delta, sine_sq, orientation) uses decimal and avoids small-arm subtraction.
This is not a general multiport inverse solver.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from math import isqrt

class Quad:
    """a+b sqrt(d), for a positive nonsquare rational d (or b=0).
    All objects in one calculation must have the same radicand.
    """
    __slots__=("a","b","d")
    def __init__(self,a=0,b=0,d=2):
        self.a,self.b,self.d=F(a),F(b),F(d)
    def cast(self,y):
        if isinstance(y,Quad):
            if y.d!=self.d:
                raise ValueError("different basis")
            return y
        return Quad(y,0,self.d)
    def __add__(self,y):
        y=self.cast(y);return Quad(self.a+y.a,self.b+y.b,self.d)
    __radd__=__add__
    def __neg__(self):
        return Quad(-self.a,-self.b,self.d)
    def __sub__(self,y):
        return self+-self.cast(y)
    def __rsub__(self,y):
        return self.cast(y)+-self
    def __mul__(self,y):
        y=self.cast(y)
        return Quad(self.a*y.a+self.b*y.b*self.d,self.a*y.b+self.b*y.a,self.d)
    __rmul__=__mul__
    def __truediv__(self,y):
        y=self.cast(y); N=y.a*y.a-y.b*y.b*y.d
        if not N:
            raise ZeroDivisionError
        return self*Quad(y.a/N,-y.b/N,self.d)
    def __rtruediv__(self,y):
        return self.cast(y)/self
    def __eq__(self,y):
        try:
            q=self-y
            return not q.a and not q.b
        except (TypeError,ValueError):
            return False
    def __repr__(self):
        return f"Quad({self.a!s},{self.b!s},{self.d!s})"
    def sign(self):
        a,b=self.a,self.b
        sig=lambda x:int(x>0)-int(x<0)
        if not b or not a or sig(a)==sig(b):
            return sig(a) or sig(b)
        return sig(a)*sig(a*a-b*b*self.d)
    def decimal(self,digits=60):
        with localcontext() as c:
            c.prec=digits+16
            D=lambda q:Decimal(q.numerator)/Decimal(q.denominator)
            h=D(self.d).sqrt()
            if self.a*self.b<0:
                val=D(self.a*self.a-self.b*self.b*self.d)/(D(self.a)-D(self.b)*h)
            else:
                val=D(self.a)+D(self.b)*h
            c.prec=digits
            return +val

def qs(d):
    d=F(d)
    a,b=isqrt(d.numerator),isqrt(d.denominator)
    if a*a==d.numerator and b*b==d.denominator:
        return Quad(F(a,b))
    return Quad(0,1,d)

def fit(delta,cosine):
    """Return exact (x, R, weights(a,b,c,d), detD). a goes to -u, b to +u."""
    delta,gamma=F(delta),F(cosine)
    if not 0<delta<1 or abs(gamma)>1:
        raise ValueError("delta in (0,1); cosine in [-1,1]")
    sigma=1-gamma*gamma
    r=(1-delta)*sigma/delta
    x=2/(3+qs(9+48*r))
    R=1/(delta*(F(2,3)+x))
    total=R*(1-x)
    diff=2*gamma*x*R
    a,b=(total+diff)/2,(total-diff)/2
    c=2*x*R
    return x,R,(a,b,c,c),4*x*R*R

def stable(delta,sine_sq,orientation=1,digits=60):
    """Provide sine squared directly when cosine is too close to +-1 to round.
    Inputs are decimal strings, integers or Decimal; orientation is +/-1.
    Output: x, R, weights, and objective. Precision is Decimal, not enclosure.
    """
    with localcontext() as ctx:
        ctx.prec=digits
        delta,sigma=Decimal(delta),Decimal(sine_sq)
        if not 0<delta<1 or not 0<=sigma<=1 or orientation not in [-1,1]:
            raise ValueError("invalid delta, sine_sq or orientation")
        r=(1-delta)*sigma/delta
        x=2/(3+(9+48*r).sqrt())
        R=1/(delta*(Decimal(2)/3+x))
        u=(1-sigma).sqrt()
        small=R*(6*r*x*x+sigma*x/(1+u))
        big=R*(1-x)-small
        c=2*x*R
        w=(big,small,c,c) if orientation>0 else (small,big,c,c)
        obj=-(2*delta.ln())+(4*x).ln()-2*(Decimal(2)/3+x).ln()-2
        return x,R,w,obj

def sibling_profile(correlation):
    """Limit for root orthogonal to both children; children correlation k.
    Returns exact x_root, x_child, prefactor, with constant log(prefactor)-3.
    """
    k=F(correlation)
    if not -1<k<1:
        raise ValueError("fixed independent directions require -1<k<1")
    return F(1),qs(1/(1+k)),8/(1+k)

if __name__=="__main__":
    x,R,w,v=stable("1e-20","3e-40")
    print("x",x)
    print("weights",w)
    print("local log-det objective",v)
