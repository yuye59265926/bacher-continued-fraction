"""Exact replay for #531. Use fiber_tail_tour.py beside this file."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from fiber_tail_tour import closed_tour, tour_point, lift_parameter, distance_sq


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def circle(u,j=0):
    u=Q(u)
    a,b=(1-u*u)/(1+u*u),2*u/(1+u*u)
    for _ in range(j):
        a,b=-b,a
    return a,b


def base_criterion(u,w):
    x,y=u
    return w[0]*(x-2)**2+w[1]*(y+1)**2+w[2]*(y-1)**2


def walk_check(P,h,anchor):
    c=closed_tour(P,h,anchor)
    q=c['walk']
    assert c['connected'] and len(q)==2*len(P)-1 and q[0]==q[-1]==anchor
    assert set(q)==set(range(len(P))) and c['max_segment_sq']<=h*h
    E=0
    if c['edge_count']:
        for i,(s,t) in enumerate(zip(q,q[1:])):
            point=tour_point(c,Q(2*i+1,2*c['edge_count']))
            assert point==tuple((x+y)/2 for x,y in zip(P[s],P[t]))
            assert min(distance_sq(point,p) for p in (P[s],P[t]))<=c['net_detour_bound_sq']
            E+=1
    return E


def main():
    walks=0
    checks=0
    for d in range(1,4):
        for m in range(1,6):
            P=[tuple(Q(x,m) for x in p) for p in product(range(m+1),repeat=d)]
            checks+=walk_check(P,Q(1,m),len(P)//2)
            walks+=1
    for n in (2,4,8,16,32,64):
        # Balanced rational charts on a circle: chords form a connected
        # near-net walk; the actual full-rank spherical model uses ARCS.
        P=[circle(Q(i,n),j) for j in range(4) for i in range(n)]
        checks+=walk_check(P,Q(2,n),0)
        walks+=1
    assert closed_tour(((0,0),(2,0),(5,0)),1)['reachable']==(0,)
    assert closed_tour(((0,0),(2,0),(5,0)),2)['reachable']==(0,1)
    assert walk_check([(0,0)],1,0)==0

    rng=Random(531)
    comp=0
    for n in range(3,48):
        s=Q(1,2**n+1)
        a=lift_parameter(s)
        u,tau,w=a['base'],a['parameter'],a['weights']
        assert dot(u,u)==1 and all(z>Q(1,5) for z in w)
        d=2/u[0]
        assert (2,tau)==tuple(d*x for x in u)
        zc=circle(s,1)
        for _ in range(20):
            # Rational point of available disk and rational spherical
            # height for testing the additional coordinates' constant cost.
            v0=circle(Q(rng.randrange(0,33),32),rng.randrange(4))
            q=Q(rng.randrange(0,11),10)
            v=tuple(q*x for x in v0)
            z=circle(Q(rng.randrange(0,33),32),rng.randrange(4))
            diff=base_criterion(v,w)-base_criterion(u,w)
            assert diff==distance_sq(v,u)+2*(d-1)*(1-dot(v,u))
            assert diff>=distance_sq(v,u)
            assert dot(z,z)==dot(zc,zc)==1
            assert base_criterion(v,w)+dot(z,z)-(base_criterion(u,w)+dot(zc,zc))==diff
            comp+=1
    print('net walks',walks,'exact segment midpoint certificates',checks,'two disconnected and one singleton')
    print('three-row projection and full-rank constant-square comparisons',comp,'at 45 scales')


if __name__=='__main__':
    main()
