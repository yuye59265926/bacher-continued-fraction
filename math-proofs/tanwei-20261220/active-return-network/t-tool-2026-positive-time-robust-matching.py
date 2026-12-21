"""A298: one positive-time sample of a signed-matching heat family.

Exact rational simulator, error budgets, and certified nearest-integer
readout. No apparatus control. Group s gives N=2s+1 unit-mass vertices.
The unknown matching, when used, is only for synthetic forward checks.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations,product


def _q(x):
    if isinstance(x,float):
        raise ValueError("use exact int, decimal string, or Fraction")
    return F(x)


def exp_minus(x,tol):
    """Rational enclosure of exp(-x), x>=0, absolute width <=tol."""
    x,tol=_q(x),_q(tol)
    if x<0 or tol<=0:
        raise ValueError("nonnegative argument and positive tolerance required")
    if not x:
        return F(1),F(1)
    m=max(1,-((-x.numerator)//x.denominator))
    y=x/m
    S,term=F(1),F(1)
    for k in range(1,10000):
        term*= -y/k
        T=S+term
        if abs(term)<=tol/m:
            lo,hi=sorted((S,T))
            return max(F(0),lo)**m,min(F(1),hi)**m
        S=T
    raise ArithmeticError("enclosure iteration limit")


def graph(s,matching=(),beta=128):
    """Positive full support; group i leaves 1+2*i and 2+2*i."""
    b=_q(beta)
    if type(s) is not int or s<2 or b<128:
        raise ValueError("require s>=2 and calibrated beta>=128")
    N=2*s+1
    W={uv:b for uv in combinations(range(N),2)}
    used=set()
    for i,j,sign in matching:
        if not (0<=i<j<s) or i in used or j in used or sign not in (-1,1):
            raise ValueError("invalid labeled signed partial matching")
        used.update((i,j))
        for x,y in product((0,1),repeat=2):
            W[1+2*i+x,1+2*j+y]-=sign*(-1)**(x+y)
    return W


def heated(W,increases):
    """Calibration inputs as actual leaf labels, positive increments <=2."""
    W=dict(W)
    for v,d in increases.items():
        d=_q(d)
        if (0,v) not in W or not 0<=d<=2:
            raise ValueError("invalid calibrated root-edge increment")
        W[0,v]+=d
    return W


def return_interval(W,t,tol):
    """Unit-mass physical network, exact Poisson uniformization enclosure."""
    t,tol=_q(t),_q(tol)
    if min(t,tol)<=0 or not W:
        raise ValueError("positive time, tolerance, and edges required")
    n=1+max(j for i,j in W)
    deg=[F(0)]*n
    for (i,j),a in W.items():
        if not 0<=i<j<n or a<=0:
            raise ValueError("positive weights and ascending vertex pairs required")
        deg[i]+=a;deg[j]+=a
    mu=max(deg)
    tau=mu*t
    v=[F(1)]+[F(0)]*(n-1)
    series=F(1)
    coeff=F(1)
    for k in range(1,10000):
        x=v[:]
        for (i,j),w in W.items():
            flux=(w/mu)*(v[i]-v[j])
            x[i]-=flux
            x[j]+=flux
        v=x
        coeff*=tau/k
        series+=coeff*v[0]
        nxt=coeff*tau/(k+1)
        ratio=tau/(k+2)
        if ratio<1:
            tail=nxt/(1-ratio)
            if tail<=tol/2:
                low,high=exp_minus(tau,tol/(2*(series+tail)))
                return max(F(0),low*series),min(F(1),high*(series+tail))
    raise ArithmeticError("uniformization iteration limit")


@dataclass(frozen=True)
class Protocol:
    s:int
    beta:F
    deltas:tuple
    time:F
    budget:F
    reference:tuple
    scale:tuple


def protocol(deltas,beta=128):
    """Positive-time protocol and certified reference/normalizer."""
    d=tuple(map(_q,deltas))
    s=len(d)
    b=_q(beta)
    if s<2 or b<128 or any(not 0<=x<=2 for x in d):
        raise ValueError("invalid groups, increments, or beta")
    N=2*s+1
    t=1/(b*N)
    budget=t**3/64  # theta=2
    tol=t**3/(16384*(N+1))
    D=sum(d)
    if D:
        u=D*t
        l,h=exp_minus(u,tol*D**3/(2+u))
        I=tuple((u-2+(u+2)*x)/D**3 for x in (l,h))
    else:
        I=(t**3/6,)*2
    if I[0]<=0:
        raise ArithmeticError("normalizer is not enclosed positively")
    l,h=exp_minus(1,F(1,16384*(N+1)))
    scale=2*l*I[0],2*h*I[1]
    ref=return_interval(heated(graph(s,beta=b),{1+2*i:x for i,x in enumerate(d)}),t,budget/16)
    return Protocol(s,b,d,t,budget,ref,scale)


@dataclass(frozen=True)
class Readout:
    value:int | None
    normalized:tuple


def read(protocol,interval):
    """One positive-time observed value or interval, not its time derivative."""
    p=protocol
    if any(d.denominator!=1 for d in p.deltas):
        raise ValueError("integer rounding only for calibrated integer increments")
    l,h=map(_q,interval)
    if l>h:
        raise ValueError("reversed observation interval")
    num=(p.reference[0]-h,p.reference[1]-l)
    stable=tuple(x/y for x,y in product(num,p.scale))
    lo,hi=min(stable),max(stable)
    k=(lo+F(1,2))//1
    value=k if F(k)-F(1,2)<lo and hi<F(k)+F(1,2) else None
    return Readout(value,(lo,hi))


def separation_upper(s,beta=128):
    """Certified upper bound, all times, of a single matched-sign flip."""
    c=_q(beta)*(2*s+1)-2
    if s<2 or beta<128:
        raise ValueError("invalid family")
    _,upper=exp_minus(3,F(1,10**15))
    return 576*upper/c**3   # 288 theta exp(-3) / c**3, theta=2
