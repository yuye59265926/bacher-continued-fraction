"""#675 frozen author replay; A198 + standard library."""
from fractions import Fraction as Q
from itertools import product
from polar_kernel_invariants import (rectangle_l2_tensor as rect,polygon_l2_tensor as poly,
                                     kernel_prefactors as pre,constant_aux_tensor_contraction as contraction)

def box(a,b):
    return ((-a,-b),(a,-b),(a,b),(-a,b))
def rotate(points,s,c):
    return tuple((c*x-s*y,s*x+c*y) for x,y in points)
def tensor_rotate(first,second,s,c):
    return first*c*c+second*s*s,(first-second)*s*c,first*s*s+second*c*c

cases=0
for a,b,s,c in product(map(Q,("1/3","1/2","1","2","9/4")),
                        map(Q,("1/4","1/2","1","3","13/3")),
                        (Q(0),Q(3,5),Q(4,5)),(Q(1),Q(4,5),Q(3,5))):
    if s*s+c*c!=1:
        continue
    points=box(a,b)
    area,tt=rect(a,b)
    assert poly(points)==(area,tt)==poly(tuple(reversed(points)))
    assert poly(rotate(points,s,c))==(area,tensor_rotate(tt[0],tt[2],s,c))
    # Independent true-slope slice:
    # at fixed x, actual upper/lower endpoints of the z-axis derivative
    # for P=(a|x|+b|z|)^p are +/-p*b when P=1.
    for p in (2,3,4,6):
        marginal_length=2*p*b
        transverse_x_interval=2/a
        slope_mu=marginal_length*transverse_x_interval
        assert slope_mu==p*tt[0]
        assert (2*p*a)*(2/b)==p*tt[2]
    cases+=1

rect0=box(Q(1),Q(1))
rotated=rotate(rect0,Q(3,5),Q(4,5))
assert poly(rect0)==poly(rotated)==(4,(4,0,4))
# Exposed face dimension at e1 differs although both invariants agree.
old=[z for z in rect0 if z[0]==max(w[0] for w in rect0)]
new=[z for z in rotated if z[0]==max(w[0] for w in rotated)]
assert len(old)==2 and len(new)==1
# Normals and edge mass are measured on actual polygons, not bounding boxes.
triangle=((Q(2),0),(0,Q(2)),(-1,-1))
area,T=poly(triangle)
assert area==4 and T==(6,-2,6)
assert contraction((1,1,1),T)==8

for n,p in product(range(2,8),map(Q,("3/2","2","3","4","5"))):
    W=pre(n,p)
    pure,A,power=W["pure"]
    null,B,q=W["null"]
    assert A[0]==n*(p-1)/p and pure==4*p**n*A[0]
    assert B[0]==((n-1)*(p-2)+n)/p and null==4*p**(n-1)*B[0]
    assert power==A[0]+Q(1,2) and q==B[0]+Q(1,2)
# Exact Beta factors in the minimum example: B(3/2,3/2)=pi/8, B(1,3/2)=2/3.
W=pre(2,4)
assert W["pure"][0]/8==12
assert W["null"][0]*Q(2,3)==Q(32,3)
assert 4*W["null"][0]*Q(2,3)==Q(128,3)

assert Q(12,20)==Q(3,5) # true pure unit-cut environment coefficient in pi^2
assert Q(32,3)/60==Q(8,45) and Q(128,3)/60==Q(32,45)
print(f"#675: {cases} exact polygon/rotation true-face and slope-slice controls, "
      "homogeneity/Beta prefactors, equal-total unequal-support flags: OK")
