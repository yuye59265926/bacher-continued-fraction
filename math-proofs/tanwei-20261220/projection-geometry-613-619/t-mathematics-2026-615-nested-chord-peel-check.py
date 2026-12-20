"""#615 author replay, Python standard library."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial, sqrt
from random import Random
from nested_chord_peel import (
    local_gap_lower,nearest_band_radius,peeling_bound,radius_band,short_chord_misses)


def determinant3(M):
    a,b,c=M
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])


def sq(x):
    return x*x


def check_triples():
    R=Random(615); n=0
    for _ in range(1024):
        u,v,w=(F(R.randrange(2,17),R.randrange(2,17)) for _ in range(3))
        A=[[u,1/u,0],[0,v,1/v],[1/w,0,w]]
        assert determinant3(A)==u*v*w+1/(u*v*w)>=2
        M=max(u*u,v*v,w*w,1/(u*u),1/(v*v),1/(w*w))
        g=[F(R.randrange(-13,17),17) for _ in range(3)]
        assert sum(sq(sum(x*y for x,y in zip(row,g))) for row in A)>=sum(sq(x) for x in g)/(9*M*M)
        n+=1
    return n


def check_bounds():
    out=0
    for q in range(1,13):
        for j in range(1,14):
            a,b,eta,M=F(1,2),F(2),F(1,60),F(2)
            r=F(1,2**j)
            v=local_gap_lower(q,a,b,eta,M,r)
            assert v>0 and v==local_gap_lower(q,a,b,eta,M,r/2)*2**(q+2)
            # Unit sphere uses C=1/2: compare direct radius test for chord midpoint.
            h=F(1,3*j)
            mid2=1-h*h/4
            gap=1-mid2+h*h
            assert short_chord_misses(h,F(1,2),gap)
            assert mid2>(1-gap)**2
            out+=1
    return out


def check_peel():
    R=Random(138); n=0
    for i in range(280):
        cs=[F(R.randrange(0,300),37) for _ in range(1+i%23)]
        d=F(R.randrange(0,23),1500)
        b=[]
        for c in cs:
            b.append(c*(d+sum(b)))
        assert sum(b)==peeling_bound(cs,d)==peeling_bound(reversed(cs),d)
        n+=1
    return n


def check_radius():
    R=Random(1515); n=0; a=0
    for j in range(1,22):
        u,w,N,h,L=radius_band(j)
        inner,wi,Ni,hi,Li=radius_band(j+1)
        assert inner+wi<u and u>1
        assert h*N==w
        for s in range(1,max(2,j)):
            if j>=s+1:
                assert h<=w/F(L**(s+1))
                a+=1
        for _ in range(18):
            p=R.randrange(0,100001)
            z=u+w*F(p,100000)
            rr=nearest_band_radius(j,z)
            assert u<=rr<=u+w and ((rr-u)/h).denominator==1
            assert abs(rr-z)<=h/2
            n+=1
    return n,a


if __name__=='__main__':
    print('triples and cutoff budgets',check_triples(),check_bounds())
    print('peeling and exact radii/exponents',check_peel(),*check_radius())
