"""A411, #888: star pair-variance cap and its exact attainability test.
Positive rational arms, complete CAT(0) target class, stdlib only.
The cap is not in general the sharp factor. All factors reported squared.
"""
from fractions import Fraction as F
from math import isqrt, sqrt
from functools import total_ordering
from itertools import combinations

def _sign(x):
    return (x>0)-(x<0)

def _sg(a,b,d):
    sa,sb=_sign(a),_sign(b)
    if not sb or not d: return sa
    if not sa or sa==sb: return sb
    return sa*_sign(a*a-b*b*d)

@total_ordering
class Surd:
    """Exact real a+b sqrt(d), rational coefficients; exact cross-field comparisons."""
    def __init__(self,a=0,b=0,d=0):
        a,b,d=map(F,(a,b,d))
        if d<0: raise ValueError("negative radicand")
        n,m=isqrt(d.numerator),isqrt(d.denominator)
        if n*n==d.numerator and m*m==d.denominator:
            a,b=a+b*F(n,m),F(0)
        self.a,self.b,self.d=a,b,(d if b else F(0))
    @staticmethod
    def _cast(z): return z if isinstance(z,Surd) else Surd(z)
    def _pair(self,z):
        z=self._cast(z)
        if self.b and z.b and self.d!=z.d:
            raise ValueError("distinct fields in arithmetic; comparison is supported")
        return z,self.d or z.d
    def __add__(self,z):
        y,d=self._pair(z);return Surd(self.a+y.a,self.b+y.b,d)
    __radd__=__add__
    def __neg__(self):return Surd(-self.a,-self.b,self.d)
    def __sub__(self,z):return self+-self._cast(z)
    def __rsub__(self,z):return self._cast(z)+-self
    def __mul__(self,z):
        y,d=self._pair(z)
        return Surd(self.a*y.a+self.b*y.b*d,self.a*y.b+self.b*y.a,d)
    __rmul__=__mul__
    def __truediv__(self,z):
        y,_=self._pair(z)
        return self*Surd(y.a,-y.b,y.d)/(y.a*y.a-y.b*y.b*y.d) if y.b else Surd(self.a/y.a,self.b/y.a,self.d)
    def __rtruediv__(self,z):return self._cast(z)/self
    def _cmp(self,z):
        y=self._cast(z);a=self.a-y.a
        if self.d==y.d: return _sg(a,self.b-y.b,self.d)
        b,d,c,e=self.b,self.d,-y.b,y.d
        x,sy=_sg(a,b,d),_sign(c)
        if not x: return sy
        if not sy or x==sy: return x
        return x*_sg(a*a+b*b*d-c*c*e,2*a*b,d)
    def __eq__(self,z):return self._cmp(z)==0
    def __lt__(self,z):return self._cmp(z)<0
    def __float__(self):return float(self.a)+float(self.b)*sqrt(float(self.d))
    def __repr__(self):
        return str(self.a) if not self.b else f"({self.a} + ({self.b}) sqrt({self.d}))"

def _arm(a):
    a=tuple(map(F,a))
    if not a or min(a)<=0:raise ValueError("positive arms required")
    return a

def euclidean(a):
    """Whether the saturated additive leaf metric, not the star, is Euclidean."""
    a=_arm(a); b=[1/x for x in a]
    return sum(b)**2 >= (len(a)-2)*sum(x*x for x in b)

def _det(K):
    (a,b,c),(d,e,f),(g,h,i)=K
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def _roots(c0,c1,c2):
    if not c2:
        return [-c0/c1] if c1 else []
    d=c1*c1-4*c2*c0
    if d<0:return []
    return [Surd(-c1/(2*c2),1/(2*c2),d),Surd(-c1/(2*c2),-1/(2*c2),d)]

def _positive_affine(rows):
    """Find t satisfying x+y t>0 throughout; arithmetic is rational or one field."""
    lo=hi=None
    for x,y in rows:
        if y>0:
            root=-x/y;lo=root if lo is None else max(lo,root)
        elif y<0:
            root=-x/y;hi=root if hi is None else min(hi,root)
        elif x<=0:return None
    if lo is None:return hi-1 if hi is not None else F(0)
    if hi is None:return lo+1
    return (lo+hi)/2 if lo<hi else None

def _stationary(a):
    """(alpha, u) for positive normalized stationary points on one support.
    alpha=q-1; one representative per value/support suffices.
    """
    a=_arm(a); k=len(a)
    if k<3:return []
    b=tuple(1/x for x in a)
    P,Q=sum(a),sum(b)
    U,V=sum(x*x for x in a),sum(x*x for x in b)
    def poly(alpha):
        h=alpha/4
        return _det(((1-F(k,2),h*P,h*Q),(-Q/2,1+h*k,h*V),(-P/2,h*U,1+h*k)))
    p0,p1,p2=map(poly,map(F,(0,1,2)))
    c2=(p2-2*p1+p0)/2;c1=p1-p0-c2
    out=[]
    for alpha in _roots(p0,c1,c2):
        if not 0<alpha<1:continue
        rows=((P,Q,2*(k-2)/alpha),
              (4+alpha*k,alpha*V,2*Q),
              (alpha*U,4+alpha*k,2*P))  # B,A
        found=False
        for (p,q,r),(s,t,v) in combinations(rows,2):
            det=p*t-q*s
            if det!=0:
                B=(r*t-q*v)/det; A=(p*v-r*s)/det;found=True;break
        if not found:
            B0,B1=rows[0][2]/P,-Q/P
            if any(p*B0!=r or p*B1+q!=0 for p,q,r in rows):continue
            cs=[(F(1,2)-alpha*x*B0/4,-alpha*(x*B1+y)/4) for x,y in zip(a,b)]
            A=_positive_affine(cs)
            if A is None:continue
            B=B0+B1*A
        if any(p*B+q*A!=r for p,q,r in rows):continue
        u=tuple(F(1,2)-alpha*(B*x+A*y)/4 for x,y in zip(a,b))
        if min(u)<=0:continue
        assert sum(u)==1 and sum(v*x for v,x in zip(u,a))==A and sum(v*x for v,x in zip(u,b))==B
        if not any(alpha==old for old,_ in out):
            out.append((alpha,u))
    return out

def _intervals(a):
    order=sorted(range(len(a)),key=a.__getitem__)
    cuts=[0]+[i for i in range(1,len(a)) if a[order[i-1]]!=a[order[i]]]+[len(a)]
    return [tuple(order[i:j]) for i,j in combinations(cuts,2)]

def pair_cap(arms):
    """Return (W, optimal supports with one exact stationary weight each).
    The stored w is the ordinary barycentric probability, not the u variable.
    """
    a=_arm(arms); n=len(a)
    if n==1:return F(0),(((0,), (F(1),)),)
    if n==2:
        return F(1),(((0,1),(a[1]/sum(a),a[0]/sum(a))),)
    best=F(1); cert=[]
    for I in _intervals(a):
        if len(I)<3: continue
        x=tuple(a[i] for i in I)
        if not euclidean(x):continue
        for h,u in _stationary(x):
            q=1+h
            if q<best:continue
            raw=[w/r for w,r in zip(u,x)];den=sum(raw)
            if q>best:best=q;cert=[]
            cert.append((I,tuple(w/den for w in raw)))
    assert cert
    return best,tuple(cert)

def external_gap(arms,s):
    """Exact largest Euclidean power deficit for one outsider of arm s.
    Given a saturated Euclidean support a, returns (gap, weights).
    gap<=0 iff one Euclidean point can honor all bounds a_i+s.
    """
    a=_arm(arms);s=F(s)
    if s<=0 or not euclidean(a):
        raise ValueError("positive outsider and Euclidean support required")
    order=sorted(range(len(a)),key=a.__getitem__)
    n=len(a); cuts=[0]+[i for i in range(1,n) if a[order[i-1]]!=a[order[i]]]+[n]
    choices=[tuple(order[:j]) for j in cuts[1:]]+[tuple(order[i:]) for i in cuts[1:-1]]
    best=None;weights=None
    for I in choices:
        b=[1/a[i] for i in I];B=sum(b);V=sum(x*x for x in b);k=len(I)
        det=B*B-(k-2)*V
        if not det:
            if B!=s*V:continue
            T=_positive_affine([(x/V,1-B*x/V) for x in b])
            if T is None:continue
        else:
            T=(B-s*V)/det
        L=(B*T-1)/V
        u=[T-L*x for x in b]
        if min(u)<=0:continue
        S=sum(u)
        val=S*S-2*sum(x*x for x in u)-2*s*S-s*s
        if best is None or val>best:
            best=val;w=[F(0)]*n
            for i,x,bi in zip(I,u,b):w[i]=x*bi
            assert sum(w)==1
            weights=tuple(w)
    assert weights is not None
    return best,weights

def sharpness_certificate(arms):
    """Return (pair cap W, at_least_one_tight, rows by optimal support).
    False proves a strict gap Q<W, but does not compute Q. In each row,
    if gap<=0, the optimizer weights of external_gap give the common
    outsider position as their Euclidean barycentric combination of support.
    """
    a=_arm(arms); W,cert=pair_cap(a); rows=[]
    for I,w in cert:
        out=[a[j] for j in range(len(a)) if j not in I]
        s=min(out,default=None)
        gap,h=external_gap(tuple(a[i] for i in I),s) if s is not None else (F(0),None)
        rows.append((I,w,s,gap,h))
    return W,any(row[-2]<=0 for row in rows),tuple(rows)
