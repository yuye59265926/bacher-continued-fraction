"""A227: balanced signed regular axes and exact rational planar design checks.
z=(cos(2theta),sin(2theta)), theta is the real projection direction.
The rational subset oracle bounds F=max_I(|sum_I z|+|sum_notI z|).
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def signed_regular(m):
    """Return exponents of exp(pi*i/m), or None if balanced regular is impossible."""
    if m<3:
        raise ValueError("at least three unit directions")
    b=m;k=1
    while b%2==0:
        b//=2;k*=2
    if b==1:
        return None
    return tuple((j+m*((j//k)%2))%(2*m) for j in range(m))


def sqrt_bounds(v,base=10**10):
    v=Q(v)
    if v<0 or base<=0: raise ValueError("bad squared radius")
    u=v*base*base
    k=isqrt(u.numerator//u.denominator)
    x=Q(k,base)
    return x,x if x*x==v else Q(k+1,base)


def polygon_bound(Z):
    Z=[tuple(map(Q,z)) for z in Z]
    if any(x*x+y*y!=1 for x,y in Z):
        raise ValueError("each doubled direction must be unit")
    sx=sum(x for x,y in Z);sy=sum(y for x,y in Z)
    L=U=Q(0)
    for I in product((0,1),repeat=len(Z)):
        x=sum(a*z[0] for a,z in zip(I,Z))
        y=sum(a*z[1] for a,z in zip(I,Z))
        a,b=sqrt_bounds(x*x+y*y)
        c,d=sqrt_bounds((sx-x)**2+(sy-y)**2)
        L=max(L,a+c);U=max(U,b+d)
    return L,U


def improved_four():
    return ((Q(1),Q(0)),(Q(-3,5),Q(4,5)),(Q(-4,5),Q(-3,5)),(Q(-9,41),Q(-40,41)))


if __name__=="__main__":
    print("m=6 exactly balanced root exponents:",signed_regular(6))
    print("four directions rational F bracket:",polygon_bound(improved_four()))
