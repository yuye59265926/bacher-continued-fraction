"""#670 exact author replay. Standard library + A193."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from tangency_mass_scales import (sphere_pi_mass as S,cylinder_mass as C,
          asymptotic_coefficients as limit,higher_order_mass as H,nondegenerate_tangency_pi as N)

def determinant(A,B,C):
    return (A[0]*(B[1]*C[2]-B[2]*C[1])-A[1]*(B[0]*C[2]-B[2]*C[0])
                                                +A[2]*(B[0]*C[1]-B[1]*C[0]))
def color(get):
    return sum((-1)**(5-sum(l))*get(l) for l in product((0,1),repeat=5))/factorial(5)

# Direct true normal columns and cut determinant before extracting colors.
W=((Q(0),Q(1,6)),(Q(1,2),Q(4,6)),(Q(1),Q(1,6)))
def per_arc(R,c,delta,b,s,eta,k,sphere):
    def ordinary(l):
        alpha,beta,gamma=sum(l[:3]),l[3],l[4]
        T=alpha+beta+gamma
        def f(rho,tau):
            J=abs(determinant((alpha*c/R,alpha*delta/R,0),(beta,0,0),
                     (0,0,alpha*rho*(1/R if sphere else 0)+gamma*eta)))
            p0=alpha*rho*c/R+beta*tau
            return J*(T-k*p0)*(T+k*p0)
        return s*b*sum(u*v*f(s*r,b*z) for r,u in W for z,v in W)
    return color(ordinary)

tested=0
for R,z,s,eta,k in product(map(Q,("1","3/2")),map(Q,("1/15","1/8","1/3")),
                           map(Q,("1/2","3/4")),map(Q,("0","1/2")),map(Q,("0","1"))):
    ell,b=Q(5,4),Q(3,4)
    c=R*(1-z*z)/(1+z*z)
    delta=2*R*z/(1+z*z)
    coeff,rad=C(R,c,b,s,eta,k,ell)
    assert delta*delta==rad
    assert 2*delta*per_arc(R,c,delta,b,s,eta,k,True)==S(R,c,b,s,eta,k)
    assert 4*ell*per_arc(R,c,delta,b,s,eta,k,False)==coeff*delta
    tested+=1

assert limit(1,1,Q(1,2),Q(1,2),1,1)==(Q(23,240),(Q(11,240),2))
for j in range(3,18):
    h=Q(1,2**j)
    c=1-h
    assert abs(S(1,c,1,Q(1,2),Q(1,2),1)/h-Q(23,240))<h
    coeff,rad=C(1,c,1,Q(1,2),Q(1,2),1,1)
    assert abs(coeff*coeff*rad/h-2*Q(11,240)**2)<h

# Exact higher contact, using rational x and h=x**(2r).
for r,x in product(range(1,8),map(Q,("1/5","1/3","1/2"))):
    ell,a,b,eta=Q(7,6),Q(1,2),Q(3,5),Q(2,3)
    coeff,power=H(r,ell,a,b,eta)
    assert power==1-Q(1,2*r)
    turn=2*r*x**(2*r-1)
    def ordinary(l):
        alpha,beta,gamma=sum(l[:3]),l[3],l[4]
        J=abs(determinant((alpha,alpha*turn,0),(beta,0,0),(0,0,eta*gamma)))
        return a*b*J*sum(l)**2
    assert 4*ell*color(ordinary)==coeff*x**(2*r-1)
assert S(1,1,1,1,1,1)==0 and C(1,1,1,1,1,1,1)[1]==0
# General strictly convex contact: recover the sphere limit, and
# independently integrate the rescaled anisotropic ellipse products.
for R in (Q(1),Q(3,2),Q(3)):
    A=(1/R,0,1/R)
    aux=(Q(1,2),0,Q(1,2))
    ks=Q(1,8)/10
    ka=(Q(1,2)-Q(1,24))/20
    coeff,rad=N(A,aux,ks,ka,1)
    assert coeff/R==limit(R,1,Q(1,2),Q(1,2),1,1)[0] and rad==1/R**2
# A=diag(1/2,2), sqrt(det)=1. After multiplying by the arclength/angle factor,
# the shell term is a constant; auxiliary sine^2/cosine^2 average to 1/2.
coeff,rad=N((Q(1,2),0,2),(Q(3,2),0,1),Q(2,7),Q(3,8),Q(4,5))
independent_average=Q(4,5)*(4*Q(2,7)+2*Q(3,8)*(3+Q(1,2)))
assert rad==1 and coeff==independent_average

print(f"#670: {tested} independent exact sphere/cylinder Jacobian pairs, "
      "15 rational asymptotic checks, 21 higher-contact controls: OK")
