"""A413: CAT(0) one-short-arm critical crossover (#890).
The limit theorem is exact; floated demonstrations are not interval certificates.
Input rho is the REGULAR distribution's local log-density at its left edge.
gamma is the shift in sqrt(N) * ((1+b_N)^2-2), not a shift of log b itself.
"""
from math import exp, expm1, fsum, log1p, sqrt, sinh
from bisect import bisect_right

b0=sqrt(2)-1
K=1+b0*b0

def theta(T,rho):
    """Limiting real Euclidean saturated-prefix power gap before subtracting gamma."""
    if min(T,rho)<=0:
        raise ValueError("positive window and density required")
    Tc=sqrt(8/(rho*K))
    if T>=Tc:
        return K*(T-2*Tc/3)
    return K*T/2-2/(rho*T)+rho*K*K*T**3/96

def critical_window(gamma,rho):
    if rho<=0:
        raise ValueError("positive density required")
    Tc=sqrt(8/(rho*K))
    if gamma>=K*Tc/3:
        return gamma/K+2*Tc/3
    lo,hi=0.,Tc
    for _ in range(64):
        mid=(lo+hi)/2
        if theta(mid,rho)<gamma:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2

def coefficient(gamma,rho):
    """Limit sqrt(N)(2-Q_N)."""
    return 2/(rho*critical_window(gamma,rho))

def tilt_params(gamma,rho):
    T=critical_window(gamma,rho)
    E=2/(rho*T)
    s=2*K/(rho*E*E)
    B=s/2
    A=1-B/2 if B<=2 else sqrt(2*B)-B
    return A,B,max(0.,-A/B)

def tilt_tail(p,A,B):
    """(g(p), G(p)=int_p^1 g), where g=(A+B p)_+ has mass 1."""
    p0=max(p,0.,-A/B)
    return max(0.,A+B*p), (1-p0)*(A+B*(1+p0)/2)

def cone_capacity(q,u,nu):
    """Exact-arithmetic reusable bound on q||bar(nu)||^2 in #890's normalized cone.
    If q is a Fraction and weights are Fractions, all calculations stay exact.
    Requires positive supporting u, zero-cone-barycenter and cap -e/q on inner products.
    """
    if len(u)!=len(nu) or not u or min(u)<=0 or min(nu)<0 or sum(u)!=1 or sum(nu)!=1 or not 1<q<2:
        raise ValueError("invalid probabilities or q")
    e=2-q;M=max(v/w for v,w in zip(nu,u))
    if any(w>e/2 for w in u):
        raise ValueError("support cap e/2 already violated")
    return 2*sum(v*v for v in nu)+M*sum(v*(e-2*w) for v,w in zip(nu,u))-e

def prefix_external(logs,b):
    """Float evaluator of exact real Euclidean power, for a sorted critical prefix.
    Assumes regular logs >=0, 0<b<1, and strictly Euclidean saturated table.
    In this domain all possible positive aux supports are suffixes.
    """
    a=[exp(y) for y in logs]
    n=len(a)
    if not n or min(a)<1 or not 0<b<1:
        raise ValueError("critical prefix input required")
    bb=[1/x for x in a]
    P=n-fsum(bb)**2/fsum(v*v for v in bb)
    if P>2-1.e-9:
        raise ValueError("strictly Euclidean prefix required")
    B=V=0.
    for i in range(n-1,-1,-1):
        B+=bb[i];V+=bb[i]*bb[i];m=n-i
        det=B*B-(m-2)*V
        Ts=(B-b*V)/det
        L=(B*Ts-1)/V
        if min(Ts-L*bb[i],Ts-L*bb[-1])<-1.e-12:
            continue
        if i and max(Ts-L*bb[0],Ts-L*bb[i-1])>1.e-12:
            continue
        u=[max(0.,Ts-L*v) for v in bb[i:]]
        tot=fsum(v*w for v,w in zip(u,bb[i:]))
        u=[v/tot for v in u]
        A1=fsum(v*(1-w) for v,w in zip(u,bb[i:]))
        gap=(1-2*b-b*b)+2*(1-b)*A1+A1*A1-2*fsum(x*x for x in u)
        return gap,tuple([0.]*i+[v*w for v,w in zip(u,bb[i:])]),P
    raise ArithmeticError("no consistent numerical suffix")

def prefix_witness(logs,b):
    """Return (witnessed sqrt(N)(2-Q) UPPER ESTIMATE, external power, model m).
    This is a true Euclidean witness method when computed f and sign are exact;
    reported float value uses an explicit unoptimized uniform-u weight.
    Returns None if negative external gap was not numerically registered.
    """
    if not logs: return None
    gap,w,P=prefix_external(logs,b)
    m=len(logs)
    if gap>0: return None
    ap=fsum(expm1(x) for x in logs)/m
    am=fsum(expm1(-x) for x in logs)/m
    D=fsum(4*sinh(x/2)**2 for x in logs)/m+ap*am
    e=(D+2/m)/(1+D)
    return e,gap,m

def uniform_demo(N,gamma=0.,rho=1.,margin=None):
    """Regular mid-quantiles of Uniform[0,1/rho] plus one tuned short arm."""
    h=N**(-.5)
    T=critical_window(gamma,rho)
    margin=.8*N**(-.25) if margin is None else margin
    n=max(0,min(N,int(rho*sqrt(N)*T*(1-margin)+.5)))
    if not n:
        raise ValueError("increase N")
    logs=[(i+.5)/(rho*N) for i in range(n)]
    b=sqrt(2+gamma*h)-1
    ret=prefix_witness(logs,b)
    if ret is None:
        return None
    e,gap,m=ret
    return e/h,gap/h,m,coefficient(gamma,rho)
