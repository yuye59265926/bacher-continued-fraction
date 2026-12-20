"""#619 author replay; no third-party dependencies."""
from fractions import Fraction as F
from math import factorial
from random import Random
from full_pencil_cubature import (
    degree_for_views,exact_unit_sphere_moment,pencil_cubature,pencil_node_count,
    taylor_radial_squared)


def comps(n,d):
    if d==1:
        yield (n,)
    else:
        for j in range(n+1):
            for a in comps(n-j,d-1):
                yield (j,)+a


def check_sphere():
    R=Random(619); n=0; rules=0
    for s in range(1,7):
        for l in range(1,6 if s<=3 else 4):
            Q=list(pencil_cubature(s,l))
            assert len(Q)==pencil_node_count(s,l)
            assert all(w>0 for x,w in Q)
            assert all(abs(sum(t*t for t in x)-1)<2e-13 for x,w in Q)
            alpha=[a for j in range(2*l+1) for a in comps(j,s+1)]
            if len(Q)*len(alpha)>450000:
                alpha=R.sample(alpha,180)
            for a in alpha:
                value=0.
                for x,w in Q:
                    z=w
                    for u,v in zip(x,a):
                        z*=u**v
                    value+=z
                assert abs(value-float(exact_unit_sphere_moment(a)))<4e-13,(s,l,a,value)
                n+=1
            rules+=1
    return rules,n


def check_budget():
    n=0; z=0
    for s in range(1,17):
        for m in (1,3,17,41,257,1250,19200,1230122):
            l=degree_for_views(s,m)
            assert pencil_node_count(s,l)<=m<pencil_node_count(s,l+1)
            n+=1
    for d in range(2,16):
        for k in range(1,d):
            for l in (2,3,6,12,27,31,75):
                R=F(l+1,6)
                ans=taylor_radial_squared(d,k,l,R)
                assert ans==4*R**(2*l+d)/((2*l+k)*factorial(l+1)**2)
                assert ans<=4*R**(d-2)*F(1,4**(l+1))/(2*l+k)
                z+=1
    return n,z


if __name__=='__main__':
    print('positive cubatures and monomials',*check_sphere())
    print('view counts and Taylor tails',*check_budget())
