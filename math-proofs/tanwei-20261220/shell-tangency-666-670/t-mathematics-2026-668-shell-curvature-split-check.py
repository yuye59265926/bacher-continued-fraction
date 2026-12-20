"""Independent author replay for #668, standard library + A191."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from random import Random
from shell_curvature_split import shell_density_parts as split

def val(A):
    a,b,c=A
    return a*c-b*b
def combine(weights,matrices):
    return tuple(sum(t*M[j] for t,M in zip(weights,matrices)) for j in range(3))
def sc(s,M):
    return tuple(s*x for x in M)
def lerp(a,b,t):
    return tuple((1-t)*p+t*q for p,q in zip(a,b))

def direct(K,C,T,U,lo,hi,x):
    # Compute ordinary true Jacobian times conditional determinant first.
    # Boole integrates degree <=4 exactly in true rho, before extracting colors.
    def ordinary(bs):
        alpha=sum(bs[:3])
        def at(t):
            rho=lo+(hi-lo)*t
            A=combine((alpha,bs[3],bs[4]),(sc(rho,K),sc(x,C[0]),sc(x,C[1])))
            B=combine(bs,tuple(lerp(a,b,t) for a,b in T)+U)
            return alpha*val(A)*val(B)
        return (hi-lo)*sum(w*at(Q(j,4)) for j,w in enumerate((7,32,12,32,7)))/90
    return sum((-1)**(5-sum(bs))*ordinary(bs) for bs in product((0,1),repeat=5))/factorial(5)

rng=Random(668191)
def PSD():
    pts=[(Q(rng.randrange(-3,4),rng.randrange(1,6)),
          Q(rng.randrange(-3,4),rng.randrange(1,6))) for i in range(rng.randrange(3))]
    return tuple(sum(a for a in cs) for cs in
                 (tuple(x*x for x,y in pts),tuple(x*y for x,y in pts),tuple(y*y for x,y in pts)))
for case in range(70):
    K=PSD()
    C=(PSD(),PSD())
    T=tuple((PSD(),PSD()) for _ in range(3))
    U=(PSD(),PSD())
    lo=Q(rng.randrange(4),8)
    hi=lo+Q(rng.randrange(1,7),11)
    result=split(K,C,T,U,lo,hi)
    # Recover the three classes independently by scaling both true angular
    # auxiliary Hessians, keeping their same conditional trace covariances.
    val0,val1,val2=(direct(K,C,T,U,lo,hi,x) for x in (0,1,2))
    expected=(val0,(4*val1-val2-3*val0)/2,(val2-2*val1+val0)/2,val1)
    assert tuple(result.values())==expected and min(expected)>=0

S=(1,0,1)
cylinder=(1,0,0)
flat=(0,0,0)
Y=(0,0,1)
X=(1,0,0)
T=((S,(2,0,0)),)*3
U=(S,S)
def values(K,C):
    return tuple(split(K,C,T,U).values())
assert values(S,(Y,Y))==(Q(1,30),Q(1,10),0,Q(2,15))
assert values(cylinder,(Y,Y))==(0,Q(1,10),0,Q(1,10))
assert values(cylinder,(X,X))==(0,0,0,0)
assert values(flat,(Y,Y))==(0,0,0,0)
assert values(S,(X,Y))==(Q(1,30),Q(1,10),Q(1,30),Q(1,6))
assert values(cylinder,(X,Y))==(0,Q(1,20),Q(1,30),Q(1,12))
assert values(flat,(X,Y))==(0,0,Q(1,30),Q(1,30))
print("#668: 70 exact PSD shell tuples, all three categories independently "
      "recovered from ordinary Jacobian; seven curvature/orientation controls: OK")
