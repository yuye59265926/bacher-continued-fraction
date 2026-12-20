"""Rational finite-window separation certificates for positive zero-run models.

The model class is x[m]=u M**m v with M nonnegative row-substochastic,
sum(u)<=1, 0<=v<=1, and at most n states. Given a reference finite
exponential sum and a certified separation of one normalized pole from
the stochastic eigenvalue region Theta_n, issue:
  * short additive absolute tolerance in compressed rational powers;
  * a dyadic inward tolerance (never larger than the true bound);
  * an optional longer window with much looser relative tolerance.
No fit, angular membership search, or inference from finite samples.
"""
from fractions import Fraction as F
from math import prod


def pair(x):
    if isinstance(x,(tuple,list)):
        if len(x)!=2:
            raise ValueError("complex rationals are pairs")
        return tuple(F(t) for t in x)
    return F(x),F(0)


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def sub(a,b):
    return a[0]-b[0],a[1]-b[1]


def mul(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def norm2(a):
    return a[0]**2+a[1]**2


def maxabs(a):
    return max(abs(x) for x in a)


def inv(a):
    d=norm2(a)
    return a[0]/d,-a[1]/d


def power(a,k):
    b=F(1),F(0)
    while k:
        if k&1:
            b=mul(a,b)
        a=mul(a,a)
        k//=2
    return b


def phase_distance(n,zeta):
    """Certified lower bound Delta_n(zeta)^2/(144n) for dist(zeta,Theta_n).

    Returns zero if an orbit check detects a period <=n. Unit rational
    coordinates only; prefer a stronger independently certified bound if known.
    """
    zeta=pair(zeta)
    if type(n)!=int or n<1 or norm2(zeta)!=1:
        raise ValueError("expected n>=1 and a unit rational phase")
    q=(F(1),F(0))
    gap=F(4)
    for _ in range(n):
        q=mul(q,zeta)
        gap=min(gap,norm2(sub(q,(F(1),F(0)))))
    return gap/(144*n)


def ceil_log2(x):
    x=F(x)
    if x<=0:
        raise ValueError("log needs positive input")
    n,d=x.numerator,x.denominator
    b=n.bit_length()-d.bit_length()
    below=(d<<b)<n if b>=0 else d<(n<<(-b))
    return b+int(below)


def _ceil(a):
    a=F(a)
    return -((-a.numerator)//a.denominator)


def certificate(n,R,poles,weights,chosen,delta=None):
    """Return a certified explicit noise/window size; caller vouches supplied delta.

    For additive mode, all |error[m]| <= K**powK J**powJ over the short window
    exclude n states, where K,J and exponents are returned, not expanded.
    Relative mode uses |error[m]| <= relative_tol * R**m over its own window.
    No claim in the reverse direction (noise beyond bound may still exclude).
    """
    if type(n)!=int or n<1:
        raise ValueError("n must be positive")
    R=F(R)
    if not 0<R<1:
        raise ValueError("R must be in (0,1)")
    poles=tuple(pair(x) for x in poles)
    weights=tuple(pair(a) for a in weights)
    r=len(poles)
    if not r or len(weights)!=r or not 0<=chosen<r or len(set(poles))!=r:
        raise ValueError("expected distinct poles and matching nonzero weights")
    if any(norm2(w)>R**2 for w in poles) or any(not maxabs(c) for c in weights):
        raise ValueError("R must dominate all pole moduli; omit zero weights")
    w=poles[chosen]
    if not w[1]:
        raise ValueError("chosen pole must be nonreal")
    zeta=w[0]/R,w[1]/R
    if delta is None:
        delta=phase_distance(n,zeta)
    delta=F(delta)
    if not 0<delta<=1:
        raise ValueError("positive certified separation delta<=1 required")
    d=n+r
    e=gamma=R*delta/16
    C=F(2**(r-1),1)/(maxabs(weights[chosen])*
                       prod(maxabs(sub(w,a)) for i,a in enumerate(poles) if i!=chosen))
    amp=sum(abs(a)+abs(b) for a,b in weights)
    J=min(F(1,2),e**n/(2**(n+1)*C))
    path_cap=n**d
    h0=gamma/(4*n*2**(2*n)*(amp+1)*(2*path_cap)**2)
    K=gamma**r*h0**n/2**(2*d+1)
    powJ=(2*n)**n
    powK=(powJ-1)//(2*n-1)
    bits=powJ*ceil_log2(1/J)+powK*ceil_log2(1/K)
    tau=J/(4*(n*d+1))
    ell=_ceil(R/gamma)*(max(0,ceil_log2((amp+1)*n/tau**(2*n)))+1)
    return {"short_values":d,"K":K,"powK":powK,"J":J,"powJ":powJ,
            "dyadic_bits":bits,"relative_values":max(d,ell+2*n+1),
            "relative_tol":J/2,"separation":delta,"gamma":gamma,"amplitude":amp}


def weak_paths(u,M,v):
    """Largest simple-path entrance/exit weights, by bounded max-product DP variables."""
    u=tuple(F(x) for x in u)
    v=tuple(F(x) for x in v)
    M=[tuple(F(a) for a in row) for row in M]
    n=len(M)
    if not n or len(u)!=n or len(v)!=n or any(len(row)!=n for row in M):
        raise ValueError("dimension mismatch")
    if min(u+v)<0 or max(u+v)>1 or any(min(row)<0 or max(row)>1 for row in M):
        raise ValueError("requires nonnegative weights at most one")
    a,b=u,v
    for _ in range(n-1):
        a=tuple(max(a[j],max(a[i]*M[i][j] for i in range(n))) for j in range(n))
        b=tuple(max(b[i],max(M[i][j]*b[j] for j in range(n))) for i in range(n))
    return a,b


def continuation_bound(d,m,eps):
    """Absolute extrapolation bound for a difference of stable rational traces."""
    from math import comb
    if type(d)!=int or type(m)!=int or d<1 or m<0 or F(eps)<0:
        raise ValueError("invalid rational continuation parameters")
    return F(eps)*d*2**d*comb(m+d-1,d-1)


def demo_reference():
    """The four inverse poles/weights of Q_critical(0^(m+1)) from #575."""
    R=F(1,64)
    t=(F(-3,5),F(4,5))
    d=((F(1),F(0)),t,(t[0],-t[1]),(F(9,10),F(0)))
    weights=[]
    for i,w in enumerate(d):
        a=(F(1),F(0))
        for j,z in enumerate(d):
            if j!=i:
                a=mul(a,sub((F(1),F(0)),mul(z,inv(w))))
        y=inv(a)
        weights.append((R*y[0],R*y[1]))
    return R,tuple((R*a,R*b) for a,b in d),tuple(weights),1


def main():
    for n in (4,8,12):
        C=certificate(n,*demo_reference())
        print("n",n,"short values",C["short_values"],"safe bits",C["dyadic_bits"],
              "relative values",C["relative_values"],
              "relative safe bits",ceil_log2(1/C["relative_tol"]))


if __name__=="__main__":
    main()
