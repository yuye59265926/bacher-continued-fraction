"""Exact fixed-response encoding for moving scalar least-squares centers.

Public filename duplicate_row_scalarization.py. All arithmetic is Fraction.
For each row a and fixed interval (l,u), put two identical rows with
responses l,u. Encode any strict interior center c with desired positive
total h; the squared loss is h*(a*x-c)^2 + constant. Decode and average
are exact. Does not optimize over x or detect projection openness.
stdin JSON: matrix, intervals, centers, totals. Run --demo for an example.
"""
from fractions import Fraction as Q
import argparse
import json
import sys


def _intervals(bounds):
    I=tuple(tuple(map(Q,b)) for b in bounds)
    if any(len(b)!=2 or b[0]>=b[1] for b in I):
        raise ValueError('each interval needs two strictly increasing endpoints')
    return I


def model(matrix, intervals):
    A=tuple(tuple(map(Q,a)) for a in matrix)
    I=_intervals(intervals)
    if len(A)!=len(I) or (A and any(len(a)!=len(A[0]) for a in A)):
        raise ValueError('fixed matrix or interval shape mismatch')
    return {'expanded_matrix':tuple(a for row in A for a in (row,row)),
            'responses':tuple(e for pair in I for e in pair)}


def encode(intervals,centers,totals):
    I=_intervals(intervals)
    c=tuple(map(Q,centers))
    h=tuple(map(Q,totals))
    if len(c)!=len(I) or len(h)!=len(I):
        raise ValueError('centers/weights must match the paired rows')
    out=[]
    for (l,u),k,s in zip(I,c,h):
        if not l<k<u or s<=0:
            raise ValueError('strict interior center and strictly positive total required')
        out.extend((s*(u-k)/(u-l),s*(k-l)/(u-l)))
    return tuple(out)


def decode(intervals,weights):
    I=_intervals(intervals)
    w=tuple(map(Q,weights))
    if len(w)!=2*len(I) or any(x<=0 for x in w):
        raise ValueError('strictly positive input pair weights required')
    h,c,offset=[],[],[]
    for j,(l,u) in enumerate(I):
        v,z=w[2*j:2*j+2]
        h.append(v+z)
        k=(v*l+z*u)/(v+z)
        c.append(k)
        offset.append(v*l*l+z*u*u-(v+z)*k*k)
    return {'totals':tuple(h),'centers':tuple(c),'offsets':tuple(offset),
            'objective_constant':sum(offset)}


def mix(wa,wb,theta=Q(1,2)):
    """Raw equal mixing by default; normalize inputs first if desired."""
    a,b=tuple(map(Q,wa)),tuple(map(Q,wb))
    t=Q(theta)
    if len(a)!=len(b) or not 0<=t<=1 or any(x<=0 for x in a+b):
        raise ValueError('positive matching weights and factor in [0,1] required')
    return tuple(t*x+(1-t)*y for x,y in zip(a,b))


def _json(x):
    if isinstance(x,Q):
        return int(x) if x.denominator==1 else str(x)
    raise TypeError('expected Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    a=p.parse_args()
    data=({'matrix':[[1,0],[0,1]],'intervals':[[0,2],[-2,2]],
           'centers':['3/2','-1/2'],'totals':[1,'1/4']}
          if a.demo else json.load(sys.stdin))
    fixed=model(data['matrix'],data['intervals'])
    w=encode(data['intervals'],data['centers'],data['totals'])
    out={'model':fixed,'weights':w,'effective_objective':decode(data['intervals'],w)}
    print(json.dumps(out,default=_json,sort_keys=True))


if __name__=='__main__':
    main()
