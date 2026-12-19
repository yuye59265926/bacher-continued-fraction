"""Safe rational dyadic length-tail certificate for regularization paths.

Public filename dyadic_path_tail.py; stdlib only.
Preconditions: for 0<s<t<=2^-valid_from, the path has the log-energy
inequality of #532 (e.g. F+tG quadratic with combined Hessian >=m I),
and endpoint value gap Delta(t)<=D*t^alpha. This tool does NOT infer
that power envelope from sample data.
JSON keys coefficient, exponent, energy_modulus, optional valid_from,
and either n (query at t=2^-n) or target_length (sufficient cutoff).
"""
import argparse
from fractions import Fraction as Q
from math import isqrt
import json
import sys


def ceil(q):
    return -((-q.numerator)//q.denominator)


def _sqrt_up(x,bits):
    if x<0 or type(bits) is not int or bits<0:
        raise ValueError('invalid radicand or precision')
    if not x: return Q(0)
    scale=1<<bits
    z=ceil(x*scale**2)
    r=isqrt(z)
    if r*r<z:r+=1
    return Q(r,scale)


def _base(coefficient,exponent,energy_modulus,bits):
    D,a,m=map(Q,(coefficient,exponent,energy_modulus))
    if D<0 or a<=0 or m<=0:
        raise ValueError('require D>=0, alpha>0, m>0')
    # Annulus length <= sqrt(D/m)*2^(-alpha*j/2), since log 2 < 1.
    # Each block of B annuli decays by a factor at most 1/2.
    B=ceil(2/a)
    return a, B, 2*B*_sqrt_up(D/m,bits)


def tail_bound(coefficient,exponent,energy_modulus,n,valid_from=0,bits=24):
    if type(n) is not int or type(valid_from) is not int or not 0<=valid_from<=n:
        raise ValueError('outside the certified dyadic tail')
    a,B,C=_base(coefficient,exponent,energy_modulus,bits)
    z=a*n/2
    k=z.numerator//z.denominator
    return {'n':n,'t':Q(1,1<<n),'length_upper':C/(1<<k),
            'block_size':B,'rounded_decay_power':k}


def cutoff(coefficient,exponent,energy_modulus,target_length,valid_from=0,bits=24):
    e=Q(target_length)
    if e<=0 or type(valid_from) is not int or valid_from<0:
        raise ValueError('positive length goal and valid initial index required')
    a,B,C=_base(coefficient,exponent,energy_modulus,bits)
    r=C/e
    k=max(0,r.numerator.bit_length()-r.denominator.bit_length())
    while r>1<<k:k+=1
    n=max(valid_from,ceil(2*Q(k)/a))
    return tail_bound(coefficient,exponent,energy_modulus,n,valid_from,bits)


def _json(x):
    if isinstance(x,Q):
        return int(x) if x.denominator==1 else str(x)
    raise TypeError('expected Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    a=p.parse_args()
    d=({'coefficient':2,'exponent':'1/3','energy_modulus':1,
        'target_length':'1/1000'} if a.demo else json.load(sys.stdin))
    out=cutoff(**d) if 'target_length' in d else tail_bound(**d)
    print(json.dumps(out,default=_json,sort_keys=True))


if __name__=='__main__':
    main()
