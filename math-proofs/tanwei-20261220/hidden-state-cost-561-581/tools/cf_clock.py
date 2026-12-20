"""Continued-fraction size certificates for the cooled rotation clock.

For a rational interval containing the normalized phase alpha=theta/(2*pi):
gap_certificate gives the exact extremizing denominator over q<=Q whenever
a near convergent certifies the gap; forecast uses just convergents and their
multiples to bound F(eps) = min{q: ||q alpha||/q^2 <= eps}.
clock_bounds transfers this to rigorous hidden-state size bounds.
Standard library only. JSON input uses either
 {"partials":[0,2,2,2],"eta":"..."}
 or {"lo":"...","hi":"...","p":...,"q":...,"Q":...}.
"""
from fractions import Fraction as F
from math import gcd
import json
import sys


def _f(x):
    if isinstance(x,float):raise TypeError("supply exact rationals")
    return F(x)


def ceil(x):
    return -(-x.numerator//x.denominator)


def convergents(partials):
    a=list(partials)
    if not a or not all(isinstance(x,int) for x in a) or min(a[1:],default=1)<1:
        raise ValueError("need a nonempty regular CF prefix")
    p0,q0,p1,q1=0,1,1,0
    out=[]
    for b in a:
        p0,p1=p1,b*p1+p0
        q0,q1=q1,b*q1+q0
        out.append((p1,q1))
    return out


def phase_interval(partials):
    C=convergents(partials)
    p,q=C[-1];u,v=C[-2] if len(C)>1 else (1,0)
    return tuple(sorted([F(p,q),F(p+u,q+v)]))


def _abs_interval(lo,hi,p,q):
    a,b=q*lo-p,q*hi-p
    return (F(0) if a<=0<=b else min(abs(a),abs(b))),max(abs(a),abs(b))


def gap_certificate(lo,hi,p,q,Q):
    """Find a single optimal denominator for all phases in the interval."""
    lo,hi=_f(lo),_f(hi)
    if not lo<=hi or not all(isinstance(v,int) for v in (p,q,Q)) or not 1<=q<=Q or gcd(p,q)!=1:
        raise ValueError("bad interval, approximation, or size cap")
    a,b=_abs_interval(lo,hi,p,q)
    if 3*Q*b>1:raise ValueError("not a certified near-return gap")
    m=q*(Q//q)
    return dict(denominator=m,lower=a/(q*m),upper=b/(q*m))


def forecast(partials,eps):
    """Rational prefix bounds for F(eps); no scan over candidate multipliers."""
    C=convergents(partials);lo,hi=phase_interval(partials);e=_f(eps)
    if e<=0:raise ValueError("positive eps required")
    best_low=None;best_high=None;best_source=None
    for p,q in C:
        a,b=_abs_interval(lo,hi,p,q)
        # For early prefix entries the nearest numerator is not assumed.
        # Replace by an exact interval for distance to integers.
        qa,qb=q*lo,q*hi
        if ceil(qa)<=qb:low=F(0)
        else:low=min(qa-qa.numerator//qa.denominator,ceil(qb)-qb)
        v=min(F(1,2),b)
        mn=q*max(1,ceil(low/(e*q*q)))
        mx=q*max(1,ceil(v/(e*q*q)))
        if best_low is None or mn<best_low:best_low=mn
        if best_high is None or mx<best_high:
            best_high=mx;best_source=q
    q_next_min=C[-1][1]+(C[-2][1] if len(C)>1 else 0)
    lower=(min(best_low,q_next_min)+1)//2
    return dict(lower=max(1,lower),upper=best_high,upper_source=best_source,
                next_denominator_min=q_next_min,phase=(lo,hi))


def clock_bounds(partials,eta):
    """Certified state-size bounds for the irrational phase in this CF cylinder."""
    e=_f(eta)
    if not 0<e<1:raise ValueError("need 0<eta<1")
    A=forecast(partials,e/12)
    B=forecast(partials,e/80)
    m=B["upper"]
    if m%2:m*=2
    if m<4:m=4
    return dict(lower=max(3,(A["lower"]+39)//40),positive_upper=m+2,
                polygon_vertices=m,phase=A["phase"])


def power_prefix(length,power):
    """Prefix of a_{n+1}=q_n**power after an initial [0;2]."""
    if not isinstance(length,int) or length<2 or not isinstance(power,int) or power<0:
        raise ValueError("bad prefix size or power")
    out=[0,2];prev,q=1,2
    while len(out)<length:
        a=q**power
        out.append(a);prev,q=q,a*q+prev
    return out


def _cli():
    x=json.load(sys.stdin)
    if "partials" in x:out=clock_bounds(x["partials"],x["eta"])
    else:out=gap_certificate(x["lo"],x["hi"],x["p"],x["q"],x["Q"])
    print(json.dumps(out,default=str))


if __name__=="__main__":
    _cli()
