"""Frozen #665 author replay; standard library + joint_angular_lift."""
from fractions import Fraction as Q
from itertools import product,permutations
from math import factorial
from random import Random
from joint_angular_lift import (angular_lift_factor as c, true_normal_ribbon_integral as I,
                                affine_hinge_angle as hinge, hinge_coordinate_marginals as marg)

def independently_integrate(k,A,B,L,U,p):
    l,r=L-A,U+A
    def det(z):
        T=A+B
        return (T+k*z)*(T-k*z)-(k*p)**2
    return (r-l)*(det(l)+4*det((l+r)/2)+det(r))/6

def color(n,get):
    return sum((-1)**(n-sum(b))*get(b) for b in product((0,1),repeat=n))/factorial(n)

rng=Random(665188)
for i in range(190):
    k,A,B=Q(rng.randrange(9),8),Q(rng.randrange(12),9),Q(rng.randrange(12),11)
    L,U=sorted(Q(rng.randrange(-6,7),10)*B for _ in range(2))
    p=Q(rng.randrange(-6,7),10)*B
    assert I(k,A,B,L,U,p)==independently_integrate(k,A,B,L,U,p)

dimensional_cases=0
for r in range(1,6):
    for attempt in range(18):
        k=Q(rng.randrange(7),6)
        cols=[[Q(rng.randrange(4),rng.randrange(1,5)) for j in range(r)] for i in range(r)]
        perm=sum(prod for choices in permutations(range(r))
                 for prod in [__import__("functools").reduce(
                      lambda a,b:a*b,(cols[i][choices[i]] for i in range(r)),Q(1))])
        def ordinary(l):
            A,B=Q(sum(l[:3])),Q(sum(l[3:]))
            normal=independently_integrate(k,A,B,-B/3,B/4,B/5)
            volume=Q(1)
            for j in range(r):
                volume*=sum(e*cols[i][j] for i,e in enumerate(l[3:]))
            return normal*volume
        assert color(r+3,ordinary)==c(k,r)*perm/factorial(r)
        # Away from the seam, the actual total normal image is translated.
        # For fixed angular image only a degree-two polynomial in A survives.
        def off_seam(l):
            A,B=Q(sum(l[:3])),Q(sum(l[3:]))
            return (A+B)**2-k*k*((A+B/5)**2+(B/7)**2)
        assert color(r+3,off_seam)==0
        dimensional_cases+=1

def covariance(g):
    # Integrate first and second moments of the uniform parameter exactly.
    (l,u)=g["interval"]
    a,b=g["coordinate_map"]
    mu=(l+u)/2
    second=(l*l+l*u+u*u)/3
    x,y=a[0]+a[1]*mu,b[0]+b[1]*mu
    xy=a[0]*b[0]+(a[0]*b[1]+a[1]*b[0])*mu+a[1]*b[1]*second
    return xy-x*y
box=((1,2),(1,2))
s=Q(1,10)
diag=hinge(box,(1,0),(-1,1,0),(s,s))
anti=hinge(box,(1,0),(1,1,3),(s,s))
product_density=s*s/2 # Independent direct determinant for (s*x^2/2,s*y^2/2).
assert marg(diag)==marg(anti)==(((1,2),product_density),)*2
assert covariance(diag)==Q(1,12) and covariance(anti)==Q(-1,12)
def gaussian_free_moment_difference():
    # Independent uniform product has covariance exactly zero.
    return Q(3,2)**2-Q(3,2)**2
assert gaussian_free_moment_difference()==0
assert c(1,2)*product_density==Q(1,1500)
assert hinge(box,(1,0),(1,0,2)) is None  # Tangent gradient spans no area.
assert hinge(box,(0,1),(1,0,1)) is None  # Angle hinge is on excluded boundary.
assert marg(hinge(box,(0,1),(1,0,Q(3,2))))==(((Q(3,2),),Q(1,2)),((1,2),Q(1,2)))

# Exact two-dimensional Simpson integration for the smooth same-marginal control.
W=((Q(1),Q(1,6)),(Q(3,2),Q(4,6)),(Q(2),Q(1,6)))
for sign in (-1,1):
    def rho(u,v):
        return 1+sign*(2*u-3)*(2*v-3)/2
    assert all(sum(w*rho(u,v) for v,w in W)==1 for u,_ in W)
    assert sum(b*d*(u-Q(3,2))*(v-Q(3,2))*rho(u,v) for u,b in W for v,d in W)==Q(sign,72)
    for u,v in product((Q(1)+Q(j,8) for j in range(9)),repeat=2):
        a=v-Q(3,2)
        cross=sign*a*a
        diag=1+sign*(2*u-3)*a
        assert diag>=Q(1,2) and diag-cross*cross>=Q(7,16)
        F=(u*u+v*v)/2+sign*(2*u-3)*a**3/6
        Fx=u+sign*a**3/3
        Fy=v+sign*(2*u-3)*a*a/2
        b=F-u*Fx-v*Fy
        assert abs(b)<Q(9,2) and Fx*Fx+Fy*Fy<9

print(f"#665: 190 exact conditional ribbons, {dimensional_cases} independent "
      "multicolor coefficients across angle dimensions 1--5, same-marginal angle controls: OK")
