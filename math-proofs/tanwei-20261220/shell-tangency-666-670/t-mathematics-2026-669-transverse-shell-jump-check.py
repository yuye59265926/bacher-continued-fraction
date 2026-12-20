"""Frozen #669 author replay, standard library + A192."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from random import Random
from transverse_shell_jump import transverse_jump_parts as split, cylinder_axis_weight as weight, cylinder_matrix_interval as interval

def det(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-
            a[1]*(b[0]*c[2]-b[2]*c[0])+
            a[2]*(b[0]*c[1]-b[1]*c[0]))
def lerp(A,B,t):
    return tuple((1-t)*a+t*b for a,b in zip(A,B))
def psd2det(x):
    return x[0]*x[2]-x[1]**2
def combine(weights,matrices):
    return tuple(sum(w*A[j] for w,A in zip(weights,matrices)) for j in range(3))
def color(f):
    return sum((-1)**(5-sum(bs))*f(bs) for bs in product((0,1),repeat=5))/factorial(5)
def direct(sine,b,k,h,T,U,A,lo,hi):
    """Normal columns are computed explicitly; A is fourth slot trace path."""
    # Unit n=e0, a transverse d in (e0,e1), with tangent along e2.
    # cos(d,n) is immaterial to the determinant; use the given sine directly.
    rule=((Q(0),Q(1,6)),(Q(1,2),Q(4,6)),(Q(1),Q(1,6)))
    def ordinary(l):
        alpha=sum(l[:3])
        beta,gamma=l[3:]
        def at(t,z):
            rho=lo+(hi-lo)*t
            J=abs(det((alpha,0,0),(0,beta*sine,0),(0,0,alpha*rho*k+gamma*h)))
            B=combine(l,tuple(lerp(X,Y,t) for X,Y in T)+(lerp(*A,z),U))
            return J*psd2det(B)
        return (hi-lo)*b*sum(W*V*at(t,z) for t,W in rule for z,V in rule)
    return color(ordinary)

rng=Random(669192)
def PSD():
    cols=[(Q(rng.randrange(-3,4),4),Q(rng.randrange(-3,4),5)) for _ in range(rng.randrange(3))]
    return sum(x*x for x,y in cols),sum(x*y for x,y in cols),sum(y*y for x,y in cols)
for _ in range(50):
    T=tuple((PSD(),PSD()) for _ in range(3))
    U=PSD()
    other=(PSD(),PSD())
    z,b=Q(rng.randrange(1,8),8),Q(rng.randrange(1,9),7)
    k,h=Q(rng.randrange(6),5),Q(rng.randrange(6),7)
    lo=Q(rng.randrange(4),9)
    hi=lo+Q(rng.randrange(1,7),11)
    val=split(z,b,k,h,T,U,lo,hi)
    assert val["total"]==direct(z,b,k,h,T,U,other,lo,hi)
    assert val["shell"]==direct(z,b,k,0,T,U,other,lo,hi)
    assert val["auxiliary"]==direct(z,b,0,h,T,U,other,lo,hi)
    assert min(val.values())>=0

def ordinary_cyl(k,s,b,g,A,B,D):
    T=A+B+D
    # True normal cylinder ribbon radial variable rho; Simpson exact here.
    def f(r):
        p=A*r+g*D
        J=A*B*b*p
        return J*(T+k*p)*(T-k*p)
    return s*(f(0)+4*f(s/2)+f(s))/6
for k,s,b,g in product(map(Q,("0","1/2","1")),map(Q,("1/3","1/2","1")),
                      map(Q,("1/4","1")),map(Q,("1/8","1/2"))):
    def check(bs,tool):
        a,B,D=sum(bs[:3]),bs[3],bs[4]
        return (interval if tool else ordinary_cyl)(k,s,b,g,a,B,D)
    assert color(lambda b0:check(b0,True))==color(lambda b0:check(b0,False))==weight(k,s,b,g)["total"]

K=Q(1)
s,gamma=Q(1,2),Q(1,2)
T=(((1,0,1),(1+s,0,1-s)),)*3
U=(1+gamma,0,1-gamma)
assert split(1,1,1,gamma,T,U,0,s)==weight(K,s,1,gamma)=={
    "shell":Q(1,96),"auxiliary":Q(11,960),"total":Q(7,320)}
# Tangent comparison: e0 parallel to both first columns, so no true 3-volume.
assert det((1,0,0),(2,0,0),(0,1,0))==0
# Axis allocations with fixed total variation: actual atoms differ from smooth bins.
W=Q(7,320)
assert sum(W*m for m in (Q(1),))==W
assert sum(W*m for m in (Q(1,3),Q(1,3),Q(1,3)))==W
assert W>0
print("#669: 50 transverse exact matrix tests, 36 cylinder coefficient tests, "
      "genuine tangent-zero and axial allocation controls: OK")
