"""Frozen #671 author replay; A194 plus standard library."""
from fractions import Fraction as Q
from math import factorial
from itertools import product
from random import Random
from degenerate_contact_kernel import true_level_coefficients as C, anisotropic_kernel_terms as K, tangent_ribbon_local as loc

def det(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))
def mv(A,v):
    return (A[0]*v[0]+A[1]*v[1],A[1]*v[0]+A[2]*v[1])
W=((Q(0),Q(1,6)),(Q(1,2),Q(4,6)),(Q(1),Q(1,6)))

def independent(grad,H,L,b,s,k,mode):
    T=(-grad[1],grad[0])
    U,V=mv(H,T),mv(L,T)
    def ordinary(l):
        alpha,beta,gamma=sum(l[:3]),l[3],l[4]
        norm=alpha,alpha*grad[0],alpha*grad[1]
        jump=beta,0,0
        def at(r,t):
            p0=alpha*r+beta*t
            D=(alpha+beta+gamma-k*p0)*(alpha+beta+gamma+k*p0)
            turn=(0,)+tuple((alpha*r*u if mode!="aux" else 0)+
                            (gamma*v if mode!="shell" else 0) for u,v in zip(U,V))
            return abs(det(norm,jump,turn))*D
        return s*b*sum(a*c*at(s*r,b*t) for r,a in W for t,c in W)
    return sum((-1)**(5-sum(l))*ordinary(l) for l in product((0,1),repeat=5))/factorial(5)

rng=Random(671194)
for i in range(48):
    r=rng.randrange(2,6)
    x=Q(rng.randrange(1,8),11)
    z=Q(rng.randrange(-5,6),13)
    G=(2*x,2*r*z**(2*r-1))
    H=(2,Q(0),2*r*(2*r-1)*z**(2*r-2))
    a,c=Q(rng.randrange(-5,6),3),Q(rng.randrange(-5,6),7)
    L=(a*a,a*c,c*c)
    b,s,k=Q(rng.randrange(1,8),8),Q(rng.randrange(1,8),8),Q(rng.randrange(5),4)
    ground=loc(G,H,L,b,s,k)
    assert ground==(independent(G,H,L,b,s,k,"shell"),independent(G,H,L,b,s,k,"aux"))
    assert sum(ground)==independent(G,H,L,b,s,k,"full")

# Exact true domain scaling, without evaluating beta integrals numerically.
scales=0
for r,t in product(range(2,9),map(Q,("1/2","1/3","2/3","3/4"))):
    u,v=Q(1,3),Q(2,5)
    h=t**(2*r)
    x,z=t**r*u,t*v
    assert x*x+z**(2*r)==h*(u*u+v**(2*r))
    J=t**(r+1)
    hess0=2*r*(2*r-1)*v**(2*r-2)
    hess1=2*r*(2*r-1)*z**(2*r-2)
    assert J*hess1==t**(3*r-1)*hess0
    assert K(r,(0,0,1))["aux_z"][0]*2*r==r+1
    assert K(r,(1,0,0))["aux_x"][0]*2*r==3*r-1
    assert K(r,(0,0,0))["shell"][0]*2*r==3*r-1
    scales+=1

# Definite r=2 manuscript constants: beta factors include 2/r=1.
r2=K(2,(1,0,1))
assert r2=={
   "shell":(Q(5,4),Q(3,5),(Q(3,4),Q(3,2))),
   "aux_x":(Q(5,4),Q(11,40),(Q(3,4),Q(3,2))),
   "aux_z":(Q(3,4),Q(11,240),(Q(1,4),Q(3,2)))}
assert K(2,(1,1,1))==r2 # Off-diagonal changes no integrated kernel in this model.
assert det((1,0,0),(1,0,0),(0,1,1))==0 # True tangent-point jumps are collinear.

print(f"#671: 48 genuine normal Jacobian / conditional matrix five-color checks, "
      f"{scales} exact sublevel scalings, direction and true-tangency controls: OK")
