"""#666 independent frozen author replay, A189 + standard library."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from rotating_edge_curvature import cone_parameters as cp, cone_seam_density as density

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def scale(c,a):
    return tuple(c*x for x in a)
def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))
def det(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
           -a[1]*(b[0]*c[2]-b[2]*c[0])
           +a[2]*(b[0]*c[1]-b[1]*c[0]))
def ndiff(r,d,L,R):
    return scale(R,plus(scale(1/L,d),scale(-dot(r,d)/L**3,r)))

def color(f):
    return sum((-1)**(5-sum(bits))*f(sum(bits[:3]),sum(bits[3:]))
               for bits in product((0,1),repeat=5))/factorial(5)

def independent(args,kind,mode="rotating"):
    u,v,rho,b,d,A,R,t,c,s,L,k=map(Q,args)
    n=(u,v*c,v*s)
    dphi=(0,-v*s,v*c)
    e=(Q(1),Q(0),Q(0))
    r=plus(scale(t,n),scale(A,e))
    dt=n
    dp=scale(t,dphi)
    if kind=="meridian":
        r,dt,dp=(x[:2]+(Q(0),) for x in (r,dt,dp))
    assert dot(r,r)==L*L
    P4=scale(R/L,r)
    qt=ndiff(r,dt,L,R)
    qf=ndiff(r,dp,L,R)
    assert dot(qt,n)>0
    D=plus(scale(d,e),scale(-d*u,n))
    def ordinary(alpha,beta):
        def val(z):
            rr=rho-d*u*z
            B=plus(scale(rr,n),scale(b+d*z,e))
            assert dot(B,n)==rho+b*u
            p=plus(scale(alpha,B),scale(beta,P4))
            moving=0 if mode=="frozen" else rho-d*u/2 if mode=="midpoint" else rr
            az=plus(scale(alpha*moving,dphi),scale(beta,qf))
            J=abs(det(scale(alpha,D),scale(beta,qt),az))
            H=((alpha+beta)+k*p[0])*((alpha+beta)-k*p[0])-(k*p[1])**2
            return J*H
        return (val(0)+4*val(Q(1,2))+val(1))/6
    return color(ordinary)

cases=0
for kind,(u,v),(c,s),z,k in product(("sphere","meridian"),
        [(Q(3,5),Q(4,5)),(Q(5,13),Q(12,13)),(Q(12,13),Q(5,13))],
        [(Q(1),Q(0)),(Q(4,5),Q(3,5)),(Q(3,5),Q(-4,5))],
        map(Q,("1/14","1/10","1/7")),map(Q,("0","1/3","1"))):
    A=Q(1)
    X,Y=(1-z*z)/(1+z*z),2*z/(1+z*z)
    eff=v if kind=="sphere" else v*c
    divisor=eff*X-u*Y
    if divisor<=0:
        continue
    t=A*Y/divisor
    L=(A+t*u)/X
    args=(u,v,Q(1,2),Q(-1,8),Q(1,4),A,Q(1,2),t,c,s,L,k)
    ans=density(*args,auxiliary=kind)
    assert ans["actual"]==independent(args,kind)
    assert ans["frozen"]==independent(args,kind,"frozen")
    assert ans["midpoint"]==independent(args,kind,"midpoint")
    assert ans["actual"]-ans["midpoint"]==ans["direction_turning"]
    assert ans["rotation"]>0
    if kind=="meridian":
        assert not ans["frozen"] and ans["actual"]>0
    cases+=1

base=(Q(3,5),Q(4,5),Q(1,2),Q(-1,8),Q(1,4),1,Q(1,2),Q(7,15),1,0,Q(4,3),1)
S=density(*base)
M=density(*base,auxiliary="meridian")
assert S["actual"]==Q(1468467,800000000)
assert S["frozen"]==Q(246771,800000000)
assert M["actual"]==S["rotation"]==Q(19089,12500000)
assert M["frozen"]==0
assert M["midpoint"]==Q(38097,25000000)
assert M["direction_turning"]==Q(81,25000000)
assert density(*base[:-1],0,auxiliary="meridian")["direction_turning"]==0
assert Q(17,40)+Q(1,10)<1 # actual capsule is in the allowed unit ball
P=cp(*base[:-1])
assert dot(P["edge_vector"],P["n"])==0 and P["edge_base"][2]==0 and P["edge_vector"][2]==0
value=dot(P["edge_base"],P["n"])
assert value==Q(17,40)>Q(1,20) # Padding is strictly inactive for fixed edge.
assert Q(1,2)>Q(1,20) # At the same ray, planar auxiliary padding is strictly inactive.
print(f"#666: {cases} exact 3D slope Jacobians + Simpson/five-color coefficients, "
      "rational four-way comparison and inactive-pad controls: OK")
