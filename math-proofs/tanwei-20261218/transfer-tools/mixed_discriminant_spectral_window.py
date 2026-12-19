#!/usr/bin/env python3
"""Rational spectral-window mixed-discriminant certificate (#505).

  python3 mixed_discriminant_spectral_window.py --example
  python3 mixed_discriminant_spectral_window.py < spec.json

Tuple input: {"kind":"tuple","matrices":[...],"delta_bound":"1/10"}.
Paley input: {"kind":"paley","prime":101,"compute_exact":true}.
All tuple matrices are real rational symmetric, trace one and sum I.
The result is a certificate for the normalized ratio to van der Waerden;
no determinant coefficients of an arbitrary input tuple are computed.
"""
import argparse
from fractions import Fraction as F
from math import comb,isqrt
import json
import sys
if hasattr(sys,"set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def rat(a):
    if type(a) not in (str,int,F):
        raise ValueError("use integers or fraction strings")
    return F(a)


def psd(A):
    A=[row[:] for row in A]
    while A:
        if any(A[i][i]<0 for i in range(len(A))):
            return False
        i=next((i for i in range(len(A)) if A[i][i]>0),None)
        if i is None:
            return not any(x for row in A for x in row)
        ids=[j for j in range(len(A)) if j!=i]
        A=[[A[j][k]-A[j][i]*A[i][k]/A[i][i] for k in ids] for j in ids]
    return True


def tracecube(A):
    n=len(A)
    return sum(A[i][j]*A[j][k]*A[k][i]
               for i in range(n) for j in range(n) if A[i][j]
               for k in range(n) if A[j][k] and A[k][i])


def derweight_coeff(s,k):
    # [z^k] exp(s * sum_{ell>=2} z^ell/ell)
    p=[F(1)]
    for j in range(1,k+1):
        p.append(F(s,j)*sum(p[:j-1]))
    return p[k]


def kth_factor(n,k):
    if not 2<=k<=n:
        raise ValueError("coefficient factor needs 2 <= k <= n")
    return derweight_coeff(n,k)**2/comb(n,k)


def tail_factor(delta,start,n=None,cut=20):
    if not F(0)<=delta<=F(1,10) or start not in (3,4) or cut<start:
        raise ValueError("argument outside spectral-tail interface")
    stop=cut if n is None else min(cut,n)
    finite=sum((derweight_coeff(k,k)**2 if n is None else kth_factor(n,k))
               *delta**(k-2) for k in range(start,stop+1))
    if n is None or n>cut:
        finite+=6**(cut+1)*delta**(cut-1)/(1-6*delta)
    return finite


def bounds(n,V,delta,cubic):
    quadratic=F(n,2*(n-1))*V
    e2=V*tail_factor(delta,3,n)
    e3=V*tail_factor(delta,4,n)
    lower=max(1+V/4,1+quadratic-e2,1+quadratic+cubic-e3)
    upper=min(1+quadratic+e2,1+quadratic+cubic+e3)
    return {"dimension":n,"squared_deviation_sum":str(V),"relative_op_bound":str(delta),
            "quadratic_term":str(quadratic),"cubic_term":str(cubic),
            "normalized_ratio_lower":str(lower),"normalized_ratio_upper":str(upper),
            "dimension_free_ratio_lower":str(1+V/4),"log_ratio_lower":str(V/5),
            "remainder_le_constant_after_quadratic":str(F(5,2)*delta*V),
            "remainder_le_constant_after_cubic":str(15*delta**2*V)}


def tuple_spec(spec):
    n=len(spec["matrices"])
    if not 2<=n<=80:
        raise ValueError("supported matrix dimension 2..80")
    delta=rat(spec["delta_bound"])
    if not 0<=delta<=F(1,10):
        raise ValueError("certified relative spectral window is [0,1/10]")
    B=[[[rat(x) for x in row] for row in A] for A in spec["matrices"]]
    if any(len(A)!=n or any(len(row)!=n for row in A) for A in B):
        raise ValueError("wrong dimensions")
    if any(sum(A[i][i] for i in range(n))!=1 or
           any(A[i][j]!=A[j][i] for i in range(n) for j in range(n)) for A in B):
        raise ValueError("tuples must be symmetric with trace one")
    if any(sum(A[i][j] for A in B)!=(i==j) for i in range(n) for j in range(n)):
        raise ValueError("matrices must sum to I")
    H=[[[n*A[i][j]-(i==j) for j in range(n)] for i in range(n)] for A in B]
    for A in H:
        for sign in (-1,1):
            if not psd([[delta*(i==j)+sign*A[i][j] for j in range(n)] for i in range(n)]):
                raise ValueError("input does not satisfy the supplied spectral bound")
    V=sum(a*a for A in H for row in A for a in row)/n**2
    cubic=F(2,3*n*(n-1)*(n-2))*sum(tracecube(A) for A in H) if n>2 else F(0)
    return bounds(n,V,delta,cubic)


def prime(q):
    return q>=2 and all(q%d for d in range(2,isqrt(q)+1))


def paley_spec(spec):
    q=spec["prime"]
    if type(q) is not int or q<101 or q%4!=1 or not prime(q):
        raise ValueError("a prime q=1 mod 4, q>=101, is required")
    n=q-1;k=n//2
    delta=rat(spec.get("delta_bound","1/10"))
    if not 0<delta<=F(1,10) or q*delta**2<1:
        raise ValueError("delta must be a rational upper bound on 1/sqrt(q) in (0,1/10]")
    V=F(1,q);base=F(comb(n,k),2**n)
    out=bounds(n,V,delta,F(0))
    out.update(prime=q,variance_aggregate=str(V),base_point_probability=str(base),
               previous_single_slice_log_bound=str(F(1,17*q*n)))
    if spec.get("compute_exact",False):
        if q>3001:
            raise ValueError("optional exact coefficient is capped at prime 3001")
        a=F(q-1,4*q);b=F(q+1,2*q)
        p=sum(comb(k,j)*comb(k-j,j)*a**(2*j)*b**(k-2*j) for j in range(k//2+1))
        out["actual_point_probability"]=str(p)
        out["actual_normalized_ratio"]=str(p/base)
    return out


def solve(spec):
    if spec["kind"]=="tuple":
        return tuple_spec(spec)
    if spec["kind"]=="paley":
        return paley_spec(spec)
    raise ValueError("unknown spec kind")


def example():
    return {"kind":"paley","prime":101,"compute_exact":True}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example",action="store_true")
    args=p.parse_args()
    try:
        print(json.dumps(example() if args.example else solve(json.load(sys.stdin)),indent=2))
    except (ValueError,KeyError,TypeError,ZeroDivisionError) as e:
        print(str(e),file=sys.stderr)
        raise SystemExit(2)
