"""#672 frozen author replay (standard library + A195)."""
from fractions import Fraction as Q
from itertools import product
from weighted_contact_threshold import (weighted_regime as regime, exact_power_components as terms,
                                        perspective_hessian as PH, perspective_true_kernels as PK)

def mixed(H,F):
    return H[0]*F[2]+H[2]*F[0]-2*H[1]*F[1]
def det(H):
    return H[0]*H[2]-H[1]*H[1]

def F(x,z,r):
    return x*x/(1-z)+z**(2*r)
def closed_hessian(u,v,r):
    return (2/(1-v),2*u/(1-v)**2,
           2*u*u/(1-v)**3+2*r*(2*r-1)*v**(2*r-2))

scaled=0
for r,q,t,u,v in product(range(2,7),range(2,6),map(Q,("1/2","1/3","1/5")),
                           map(Q,("-1/3","0","1/4")),map(Q,("-2/5","0","1/3"))):
    x,z=t**r*u,t*v
    scaled0=F(x,z,r)/t**(2*r)
    expected=u*u+v**(2*r) + t*v*u*u/(1-t*v)
    assert scaled0==expected
    actual=closed_hessian(x,z,r)
    H=PH(x,z)
    assert det(H)==0
    mu=Q(2,3)
    P=(H[0],H[1],H[2]+mu*z**(2*q-2))
    assert PK(r,q,mu,x,z)==(det(actual),mixed(P,actual))
    J=t**(r+1)
    fast=3*r-1
    growth=r+2*q-1
    L=2*r*(2*r-1)
    assert J*det(actual)==2*L*v**(2*r-2)*t**fast/(1-t*v)
    assert J*mixed(P,actual)==(L*v**(2*r-2)*t**fast+
                                2*mu*v**(2*q-2)*t**growth)/(1-t*v)
    expected_order=min(fast,growth)
    assert 2*r*regime(r,2*q-2)["auxiliary"]==expected_order
    scaled+=1

# Convexity detects/forbids the sole possible mixed weighted monomial.
# For each nonzero coefficient find an exact point with negative zz Hessian.
mixed_controls=0
for r,b,d in product(range(2,9),map(Q,("-2","-1/3","1/2","3")),map(Q,("1/2","2"))):
    x=-(2*r*(2*r-1)*d+1)/(b*r*(r-1))
    assert b*r*(r-1)*x+2*r*(2*r-1)*d==-1
    mixed_controls+=1

# Beta factors from exact degree exponents; q shifted by r raises its
# first beta parameter by 1 and multiplies the integral by a/(a+3/2).
for r,q in product(range(2,8),range(2,8)):
    T=terms(r,q,Q(1,80),Q(7,240),Q(2,3))
    U=terms(r,q+r,Q(1,80),Q(7,240),Q(2,3))
    p,c,(a,b)=T["growth"]
    pp,cc,(aa,bb)=U["growth"]
    assert (pp,cc,aa,bb)==(p+1,c,a+1,b)
    assert p==Q(r+1,2*r)+Q(2*q-2,2*r)
    assert T["pure"][0]==Q(3*r-1,2*r)

for q,exp in ((2,Q(1)),(3,Q(4,3)),(4,Q(4,3))):
    assert regime(3,2*q-2)["auxiliary"]==exp
assert regime(3,None)["auxiliary"]==Q(4,3)
assert terms(3,2,Q(1),Q(1),Q(1))["pure"][1]*(Q(3,2))==120
print(f"#672: {scaled} exact nonseparable perspective kernels/scalings, "
      f"{mixed_controls} excluded convex mixed jets, axis-threshold/Beta controls: OK")
