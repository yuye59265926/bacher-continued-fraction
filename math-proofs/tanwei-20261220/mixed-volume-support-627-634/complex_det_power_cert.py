"""Exact small mixed-determinant checks and finite slice-affinity bounds.
Standard library. Complex field entries are rationals or (real,imaginary) pairs.
Finite measures are lists of (rational mass, vector). Absolute determinant
moments are enclosed for alpha=1; moments for alpha=2 and 4 are exact.
The affinity functions return rational intervals for analytic constants,
not intervals for the unknown optimal projection affinity.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt

class C:
    __slots__=("a","b")
    def __init__(self,x=0):
        if isinstance(x,C):self.a,self.b=x.a,x.b
        elif isinstance(x,(tuple,list)):self.a,self.b=map(F,x)
        else:self.a,self.b=F(x),F(0)
    def __bool__(self):return bool(self.a or self.b)
    def __add__(self,x):
        x=C(x);return C((self.a+x.a,self.b+x.b))
    def __neg__(self):return C((-self.a,-self.b))
    def __sub__(self,x):return self+(-C(x))
    def __mul__(self,x):
        x=C(x);return C((self.a*x.a-self.b*x.b,self.a*x.b+self.b*x.a))
    def norm(self):return self.a*self.a+self.b*self.b
    def __truediv__(self,x):
        x=C(x);q=self*C((x.a,-x.b));w=x.norm()
        return C((q.a/w,q.b/w))

def determinant_norm_square(rows):
    """|det(matrix)|^2 as a rational, including the empty determinant."""
    A=[list(map(C,row)) for row in rows];n=len(A);d=C(1)
    if any(len(r)!=n for r in A):raise ValueError("expected square")
    for j in range(n):
        i=next((i for i in range(j,n) if A[i][j]),None)
        if i is None:return F(0)
        if i!=j:A[i],A[j]=A[j],A[i]
        p=A[j][j];d=d*p
        for i in range(j+1,n):
            if A[i][j]:
                w=A[i][j]/p
                for k in range(j+1,n):A[i][k]=A[i][k]-w*A[j][k]
    return d.norm()

def sqrt_interval(x,bits=100):
    """Rational dyadic enclosing endpoints; exact when representable."""
    x=F(x)
    if x<0 or bits<1:raise ValueError("nonnegative radical and positive bits required")
    n=isqrt(x.numerator*x.denominator)
    if n*n==x.numerator*x.denominator:
        q=F(n,x.denominator);return q,q
    a=isqrt((x.numerator<<(2*bits))//x.denominator)
    return F(a,1<<bits),F(a+1,1<<bits)

def mixed_interval(measures,alpha=1,bits=100):
    """Bounds full complex determinant moment of independent finite laws."""
    if alpha not in (1,2,4):raise ValueError("implemented exponents are 1,2,4")
    measures=tuple(tuple((F(w),tuple(x)) for w,x in M) for M in measures)
    n=len(measures)
    if any(w<0 or len(x)!=n for M in measures for w,x in M):
        raise ValueError("wrong dimension or negative mass")
    lo,hi=F(0),F(0)
    for sample in product(*measures):
        w=F(1)
        for q,_ in sample:w*=q
        if w:
            v=determinant_norm_square([x for _,x in sample])
            a,b=sqrt_interval(v,bits) if alpha==1 else (v**(alpha//2),)*2
            lo+=w*a;hi+=w*b
    return lo,hi

def _atan_interval(q,terms):
    s=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(terms))
    v=s+F((-1)**terms,(2*terms+1)*q**(2*terms+1))
    return min(s,v),max(s,v)

def _pi_interval(terms):
    a,b=_atan_interval(5,terms);c,d=_atan_interval(239,terms)
    return 16*a-4*d,16*b-4*c

def _g(k,real):
    """Gamma(b*k+1/2)/Gamma(b*k) = rational * pi^(exponent/2)."""
    if not real or k%2==0:
        j=k//2 if real else k
        return F(j*comb(2*j,j),4**j),1
    j=(k-1)//2
    return F(4**j,comb(2*j,j)),-1

def _pi_power_interval(q,expo,terms):
    if expo==0:return q,q
    a,b=_pi_interval(terms)
    if expo<0:a,b=b,a
    return q*a**expo,q*b**expo

def sphere_prefactor_square(r,real=False,terms=35):
    """Interval for F_r^2 in the full-rank spherical affinity bound."""
    if not isinstance(r,int) or r<1 or terms<1:raise ValueError("positive r/terms required")
    q=F(r**r,factorial(r));expo=0
    for j in range(1,r+1):
        u,e=_g(j,real);q*=u*u;expo+=e
    u,e=_g(r,real);q/=u**(2*r);expo-=r*e
    return _pi_power_interval(q,expo,terms)

def projection_upper_square(n,m,ell=None,real=False,terms=35):
    """Rigorous upper bound on squared affinity of a projection to uniform m-slice.
    ell is the rank left after Palm thinning and optional complementation.
    """
    if not 0<=m<=n:raise ValueError("bad slice")
    k=min(m,n-m)
    if not k:return F(1)
    if ell is None:ell=min(k,isqrt(n-k+1))
    if not 1<=ell<=k:raise ValueError("bad residual rank")
    N=n-k+ell
    q=sphere_prefactor_square(ell,real,terms)[1]
    for j in range(ell):q*=F(N,N-j)
    return min(F(1),q)

def haar_expected_affinity_square_interval(n,m,real=False,terms=35):
    """Square of mean affinity for Haar real/complex rank-m projection, not mean square."""
    if not 0<=m<=n:raise ValueError("bad slice")
    m=min(m,n-m);q=F(comb(n,m));expo=0
    for j in range(1,m+1):
        a,e=_g(j,real);b,f=_g(n-m+j,real);q*=a*a/(b*b);expo+=e-f
    return _pi_power_interval(q,expo,terms)
