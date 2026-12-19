"""Exact inner Taylor graph adapter (Python standard library).

Given the Taylor coefficients T_{<M} of a convex boundary graph h,
a proved |h-T| <= c0*||u||**M, and a proved operator Hessian error
<= c2*||u||**(M-2) on one local ball, return T+A*(sum u_i^2)**(M/2).
This is a convex majorant on that ball, so its epigraph is an INNER
feasible approximation. The code does not infer c0,c2 from samples.

CLI minimum-order example: python inner_taylor_graph.py order 1/7
Polynomial rows are [[exponent_tuple, rational_coefficient], ...].
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import factorial,prod


def _ceil(x):
    return -((-x.numerator)//x.denominator)


def minimum_order(alpha):
    """Smallest even M from the sufficient transfer condition (M-2)alpha>=3."""
    a=Q(alpha)
    if not 0<a<=1:
        raise ValueError("alpha must be in (0,1]")
    return 2*_ceil((2+3/a)/2)


def transfer_exponents(order,alpha):
    """(point error, derivative error, integrated error exponents);
    the integrated exponent is supplied only if positive."""
    a=Q(alpha)
    m=Q(order)
    if not 0<a<=1 or m<4 or m.denominator!=1 or int(m)%2:
        raise ValueError("need alpha in (0,1] and even integer M >= 4")
    b=(m*a-1)/2
    c=min(b,(m-2)*a)-2
    return b,c,(1+c if c>-1 else None)


def _compositions(n,d):
    if d==1:
        yield (n,)
    else:
        for k in range(n+1):
            for tail in _compositions(n-k,d-1):
                yield (k,*tail)


def inner_majorant(dimension,order,terms,c0,c2):
    """Return (A, clean sparse polynomial). Require nonnegative error bounds."""
    d,m,c0,c2=map(Q,(dimension,order,c0,c2))
    if d<1 or d.denominator!=1 or m<4 or m.denominator!=1 or int(m)%2 or min(c0,c2)<0:
        raise ValueError("need d>=1, even M>=4, and nonnegative error bounds")
    d,m=int(d),int(m)
    a=max(c0,c2/m)
    out={}
    for ex,val in terms:
        ex=tuple(map(Q,ex))
        if len(ex)!=d or any(k.denominator!=1 or k<0 for k in ex) or sum(ex)>=m:
            raise ValueError("each input monomial must have degree less than M")
        ex=tuple(map(int,ex))
        out[ex]=out.get(ex,0)+Q(val)
    if a:
        q=m//2
        for k in _compositions(q,d):
            out[tuple(2*i for i in k)]=a*Q(factorial(q),prod(map(factorial,k)))
    return a,{ex:val for ex,val in out.items() if val}


def jet(poly,at):
    """Exact value, gradient, Hessian of a supplied sparse polynomial."""
    x=tuple(map(Q,at)); d=len(x)
    if any(len(p)!=d for p in poly):
        raise ValueError("query dimension mismatch")
    def deriv(indices):
        ans=Q(0)
        for p,c in poly.items():
            p=list(p)
            for i in indices:
                if not p[i]:
                    break
                c*=p[i]
                p[i]-=1
            else:
                ans+=c*prod(v**e for v,e in zip(x,p))
        return ans
    return deriv(()),tuple(deriv((i,)) for i in range(d)),tuple(
        tuple(deriv((i,j)) for j in range(d)) for i in range(d))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("order","majorant"))
    p.add_argument("args",nargs="+")
    ns=p.parse_args()
    try:
        if ns.mode=="order" and len(ns.args)==1:
            a=Q(ns.args[0])
            m=minimum_order(a)
            print(json.dumps(dict(order=m,exponents=list(map(str,transfer_exponents(m,a))))))
        elif ns.mode=="majorant" and len(ns.args)==5:
            d,m,raw,c0,c2=ns.args
            a,poly=inner_majorant(d,m,json.loads(raw,parse_float=str),c0,c2)
            print(json.dumps(dict(bump=str(a),terms=[[k,str(v)] for k,v in sorted(poly.items())])))
        else:
            p.error("order alpha; or majorant d M terms_json c0 c2")
    except (ValueError,ZeroDivisionError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
