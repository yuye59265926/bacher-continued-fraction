"""Rational regularization-path budgets and exact oscillatory WLS prefixes.

Public filename regularization_variation.py. energy_budget() checks a
NECESSARY pair inequality for convex F and m-strongly convex G.
oscillatory_prefix() constructs supporting affine functions that really
realize the reported points on one fixed three-row WLS ray, when its input
is a nonincreasing positive amplitude list with sum of squares <=3.
Stdlib; CLI --demo or JSON with mode='budget' or mode='prefix'.
"""
import argparse
from fractions import Fraction as Q
from math import isqrt
import json
import sys


def dot(a,b):
    return sum(a0*b0 for a0,b0 in zip(a,b))


def distance_sq(a,b):
    return sum((x-y)**2 for x,y in zip(a,b))


def energy_budget(parameters,points,g_values,strong_convexity):
    ts=tuple(map(Q,parameters))
    x=tuple(tuple(map(Q,a)) for a in points)
    g=tuple(map(Q,g_values))
    m=Q(strong_convexity)
    if (not ts or not x or len(set(map(len,x)))!=1 or len(ts)!=len(x) or
            len(g)!=len(ts) or ts[0]<0 or m<=0 or
            any(a>=b for a,b in zip(ts,ts[1:]))):
        raise ValueError('invalid parameters or sample data')
    contributions=[]
    defects=[]
    for i in range(len(ts)-1):
        s,t=ts[i:i+2]
        lhs=(t+s)/(t-s)*distance_sq(x[i],x[i+1])
        rhs=2*(g[i]-g[i+1])/m
        contributions.append((lhs,rhs))
        if lhs>rhs:
            defects.append(i)
    return {'passes':not defects,'defect_edges':tuple(defects),
            'contributions':tuple(contributions),
            'weighted_sum':sum(a for a,b in contributions),
            'bound':2*(g[0]-g[-1])/m,
            'squared_increment_sum':sum(distance_sq(a,b) for a,b in zip(x,x[1:]))}


def sharp_amplitudes(count):
    if type(count) is not int or count<1:
        raise ValueError('positive sample count required')
    a=[]
    k=1
    while len(a)<count:
        j=isqrt(k-1)+1  # ceil(sqrt(k))
        N=1<<(2*k-j)
        a.extend([Q(1,1<<k)]*min(N,count-len(a)))
        k+=1
    return tuple(a)


def oscillatory_prefix(amplitudes):
    d=tuple(map(Q,amplitudes))
    if (not d or any(not 0<z<=Q(1,2) for z in d)
        or any(a<b for a,b in zip(d,d[1:])) or dot(d,d)>3):
        raise ValueError('need nonincreasing amplitudes in (0,1/2] with square sum <=3')
    a=Q(1)
    lam=Q(1,8)
    data=[]
    for i,v in enumerate(d):
        x=(a,(-1)**(i+1)*v)
        height=lam*v*v
        shifted=(1+height)*lam
        t=shifted/(1-shifted)
        slope=tuple(-lam*y for y in x)
        intercept=height-dot(slope,x)
        data.append({'point':(*x,height),'t':t,'weights':(t,t,1+t),
                     'slope':slope,'intercept':intercept,'lambda':lam})
        a+=4*v*v
        lam=height/(8*512)
    return {'prefix':tuple(data),'box':((0,14),(-1,1)), 'z_cap':128,
            'response':(0,0,-1),'design':'identity'}


def _json(a):
    if isinstance(a,Q):
        return int(a) if a.denominator==1 else str(a)
    raise TypeError('expected Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    a=p.parse_args()
    d={'mode':'prefix','count':5} if a.demo else json.load(sys.stdin)
    mode=d.pop('mode')
    if mode=='budget':
        out=energy_budget(**d)
    elif mode=='prefix':
        out=oscillatory_prefix(d.get('amplitudes') or sharp_amplitudes(d['count']))
    else:
        raise ValueError('unknown mode')
    print(json.dumps(out,default=_json,sort_keys=True))


if __name__=='__main__':
    main()
