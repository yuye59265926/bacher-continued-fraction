"""Rational finite-net tours and the three-row tail lift of #531.

Public filename fiber_tail_tour.py; stdlib only. Given points and a step,
verify the short-edge graph is connected and create a closed spanning-tree
walk. Consecutive points are within step; interpolation stays within
step/2 of supplied vertices. Does not certify coverage of any unknown set.
Defaults to a four-point tour under --demo. JSON accepts points, step,
optional anchor index, time and arc_parameter (rational strings or ints).
"""
from fractions import Fraction as Q
from collections import deque
import argparse
import json
import sys


def distance_sq(a,b):
    return sum((x-y)**2 for x,y in zip(a,b))


def closed_tour(points,step,anchor=0):
    P=tuple(tuple(map(Q,p)) for p in points)
    if not P or not P[0] or any(len(p)!=len(P[0]) for p in P):
        raise ValueError('nonempty equal-dimensional points required')
    s=Q(step)
    if s<=0 or type(anchor) is not int or not 0<=anchor<len(P):
        raise ValueError('invalid step or anchor')
    S=s*s
    n=len(P)
    children=[[] for _ in P]
    seen={anchor}
    queue=deque([anchor])
    while queue:
        i=queue.popleft()
        for j in range(n):
            if j not in seen and distance_sq(P[i],P[j])<=S:
                seen.add(j)
                queue.append(j)
                children[i].append(j)
    if len(seen)!=n:
        return {'connected':False,'reachable':tuple(sorted(seen)),'anchor':anchor}
    seq=[anchor]
    stack=[(anchor,iter(children[anchor]))]
    while stack:
        i,it=stack[-1]
        j=next(it,None)
        if j is None:
            stack.pop()
            if stack: seq.append(stack[-1][0])
        else:
            seq.append(j)
            stack.append((j,iter(children[j])))
    mx=max((distance_sq(P[i],P[j]) for i,j in zip(seq,seq[1:])),default=Q(0))
    return {'connected':True,'walk':tuple(seq),'edge_count':len(seq)-1,
            'points':P,'max_segment_sq':mx,'net_detour_bound_sq':mx/4}


def tour_point(tour,time):
    t=Q(time)
    if not tour['connected'] or not 0<=t<=1:
        raise ValueError('requires a connected tour and time in [0,1]')
    seq,P=tour['walk'],tour['points']
    x=t*(len(seq)-1)
    k=x.numerator//x.denominator
    if k==len(seq)-1: return P[seq[k]]
    r=x-k
    return tuple((1-r)*a+r*b for a,b in zip(P[seq[k]],P[seq[k+1]]))


def lift_parameter(s):
    """Rational base point and fixed three observation weights; 0<s<1/8."""
    s=Q(s)
    if not 0<s<Q(1,8):
        raise ValueError('expected strict arc parameter in (0,1/8)')
    a=((1-s*s)/(1+s*s),2*s/(1+s*s))
    t=4*s/(1-s*s)
    return {'base':a,'parameter':t,'weights':(Q(1),(1-t)/2,(1+t)/2),
            'responses':(2,-1,1),'observed_coordinates':(0,1,1)}


def _json(x):
    if isinstance(x,Q):
        return int(x) if x.denominator==1 else str(x)
    raise TypeError('expected Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    a=p.parse_args()
    d=({'points':[[0,0],[1,0],[1,1],[0,1]],'step':1,
        'time':'7/12','arc_parameter':'1/16'} if a.demo else json.load(sys.stdin))
    out=closed_tour(d['points'],d['step'],d.get('anchor',0))
    if 'time' in d and out['connected']:
        out['sample']=tour_point(out,d['time'])
    if 'arc_parameter' in d:
        out['lift']=lift_parameter(d['arc_parameter'])
    print(json.dumps(out,default=_json,sort_keys=True))


if __name__=='__main__':
    main()
