"""Finite-net minimizer isolation certificate, exact rational, stdlib.

Public filename minimizer_isolation_certificate.py. Given a known h-net,
grid and anchor values of several L_j-Lipschitz objectives, mesh radius h,
and nonnegative mixing weights, certify that a mixed minimizer cannot be
outside a chosen anchor radius. The net and Lipschitz assumptions are inputs,
not conclusions. JSON stdin or --demo. No optimizer is needed.
"""
import argparse
from fractions import Fraction as Q
import json
import sys


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def isolation_certificate(points,values,anchor,anchor_values,lipschitz,weights,
                          net_radius,target_radius):
    """values is point-major. False means 'not certified', not 'false'."""
    P=tuple(tuple(map(Q,p)) for p in points)
    p0=tuple(map(Q,anchor))
    V=tuple(tuple(map(Q,v)) for v in values)
    a=tuple(map(Q,anchor_values))
    L=tuple(map(Q,lipschitz))
    w=tuple(map(Q,weights))
    h,r=Q(net_radius),Q(target_radius)
    if not P or not p0 or len(P)!=len(V) or any(len(p)!=len(p0) for p in P):
        raise ValueError('incorrect net coordinates')
    if not w or len(a)!=len(w) or len(L)!=len(w) or any(len(v)!=len(w) for v in V):
        raise ValueError('incorrect objective table dimensions')
    if not any(w) or any(x<0 for x in w+L) or h<0 or r<=0:
        raise ValueError('invalid weights, Lipschitz constants, or radius')
    lo=max(0,r-h)**2
    eligible=[i for i,p in enumerate(P) if sum((u-v)**2 for u,v in zip(p,p0))>=lo]
    lmix=dot(w,L)
    out={'mixed_lipschitz':lmix,'target_radius':r,'checked_points':len(eligible)}
    if not eligible:
        return {**out,'certified':True,'vacuous':True,'margin':None,'grid_witness':None}
    gap,j=min((dot(w,V[i])-dot(w,a),i) for i in eligible)
    lower=gap-h*lmix
    return {**out,'certified':lower>0,'vacuous':False,'margin':lower,'grid_witness':j}


def shift_bound(certificate,displacement):
    """Re-use a certificate at an anchor at most displacement away.
    Expand the target radius by the same displacement. The original
    Lipschitz conditions must also cover the new anchor value.
    """
    d=Q(displacement)
    if d<0:
        raise ValueError('anchor displacement must be nonnegative')
    margin=certificate['margin']
    lb=None if margin is None else margin-d*certificate['mixed_lipschitz']
    return {'margin':lb,'target_radius':certificate['target_radius']+d,
            'certified':lb is None or lb>0}


def demo():
    points=[(Q(i,100),) for i in range(-100,101)]
    return {'points':points,'values':[((x-Q(1,2))**2,(x+Q(1,2))**2) for (x,) in points],
            'anchor':[0],'anchor_values':[Q(1,4),Q(1,4)],'lipschitz':[3,3],
            'weights':[Q(1,2),Q(1,2)],'net_radius':Q(1,200),'target_radius':Q(1,5)}


def _json(x):
    if isinstance(x,Q):
        return int(x) if x.denominator==1 else str(x)
    raise TypeError('expected Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    a=p.parse_args()
    print(json.dumps(isolation_certificate(**(demo() if a.demo else json.load(sys.stdin))),
                     default=_json,sort_keys=True))


if __name__=='__main__':
    main()
