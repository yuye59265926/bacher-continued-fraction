"""Rational barrier certificates for the oscillatory regression closure.

Public filename oscillatory_fit_barriers.py. The height is in [0,1].
For a prescribed height-1 plateau along the circle, use peak_half_width
to exclude low points of the optimizer closure from an open primary-coordinate
slab. For a height-0 plateau, any positive epsilon below trough_epsilon_upper
makes its center a true optimizer. Tool verifies arc geometry, not that an
arbitrary supplied feasible body actually has the specified lifted plateau.
Run --demo or provide JSON with "n" (fixed example), or a custom arc.
"""
from fractions import Fraction as Q
import argparse
import json
import sys


def unit_arc(s):
    s=Q(s)
    d=1+s*s
    return ((1-s*s)/d,2*s/d)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def parameter(s):
    s=Q(s)
    if not -1<s<1:
        raise ValueError('angular parameter outside right semicircle')
    return 4*s/(1-s*s)


def plateau_certificate(center,left,right,parameter_ceiling,cut=Q(1,2)):
    s,l,u,T,c=map(Q,(center,left,right,parameter_ceiling,cut))
    if not 0<l<s<u<1 or not 0<=c<1 or not parameter(s)<T<=1:
        raise ValueError('invalid plateau, parameter window or height cutoff')
    a=unit_arc(s)
    g=min(1-dot(a,unit_arc(l)),1-dot(a,unit_arc(u)))
    mu=2/a[0]-1
    if g<=0 or mu<=0:
        raise ArithmeticError('invalid gap')
    return {'base':a,'parameter':parameter(s),'support_gap':g,'radial_multiplier':mu,
            'peak_half_width':mu*g*(1-c)/T,'trough_epsilon_upper':min(Q(1),mu*g),
            'height_cut':c,'parameter_ceiling':T,'arc':(l,s,u)}


def demo_certificate(n=3):
    if type(n) is not int or n<1:
        raise ValueError('positive plateau index required')
    s0=Q(1,8)
    s=s0/(2**n)
    z=plateau_certificate(s,7*s/8,9*s/8,parameter(s0))
    return dict(z,height=n%2,index=n)


def example_height(t):
    """Height away from s=0, where the lifted fiber is the full [0,1]."""
    t=Q(t)
    if t==0:
        raise ValueError('s=0 is explicitly multivalued')
    s0=Q(1,8)
    if t<0 or t>s0: return Q(0)
    high,highval=s0,Q(0)
    s=s0/2
    n=1
    while True:
        lo,hi=7*s/8,9*s/8
        if lo<=t<=hi:
            return Q(n%2)
        if t>hi:
            f=(t-hi)/(high-hi)
            return (1-f)*(n%2)+f*highval
        high,highval=lo,Q(n%2)
        s/=2
        n+=1


def weight_vector(tau,epsilon):
    t,e=Q(tau),Q(epsilon)
    if not 0<=t<1 or not 0<=e<=1:
        raise ValueError('invalid weight parameter')
    return (Q(1),(1-t)/2,(1+t)/2,e)


def _json(x):
    if isinstance(x,Q):
        return int(x) if x.denominator==1 else str(x)
    raise TypeError('expected Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    a=p.parse_args()
    d={'n':3} if a.demo else json.load(sys.stdin)
    out=demo_certificate(d['n']) if 'n' in d else plateau_certificate(**d)
    print(json.dumps(out,default=_json,sort_keys=True))


if __name__=='__main__':
    main()
