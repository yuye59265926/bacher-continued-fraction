"""Author replay for #660. Depends only on frozen A183, standard library."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial
from minimal_cone_secant import simplicial_contact_secant as cert, rounded_seam_factor as factor

def matrix_coeff(mats):
    """Mixed normalized determinant by independent column polarization."""
    n=len(mats)
    def determinant(A):
        out=0
        for p in permutations(range(n)):
            v=1
            for i in range(n):
                v*=A[i][p[i]]
            inversions=sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
            out+=(-1)**inversions*v
        return out
    return sum(determinant([[mats[p[j]][i][j] for j in range(n)] for i in range(n)])
               for p in permutations(range(n)))/factorial(n)

def normal_chart(u,x):
    return -2*x*u/(1-u*u), x*(1+u*u)/(1-u*u)

def hessian_color(x,t,radius,slope,curvature):
    # Direct differentiate sqrt(x*x+(s_2-psi(y)-center)**2), in (y,x,s_2,h).
    w=(-x*slope,-t,x,Q(0))
    H=[[w[i]*w[j]/radius**3 for j in range(4)] for i in range(4)]
    H[0][0]-= (t/radius)*curvature
    return H

def joint_direct(x,t,b,R,Rb):
    # Inclusion-exclusion on the actual ordinary joint fiber, before polarization.
    # The ordinary Jacobian is independently recomputed as a 2x2 determinant.
    ret=0
    for e in product((0,1),repeat=4):
        a,l2,l13,l4=e
        alpha=a+l13
        J11=alpha*t*t/R**3+l2*(t-b)**2/Rb**3
        J22=alpha*x*x/R**3+l2*x*x/Rb**3
        J12=-alpha*x*t/R**3-l2*x*(t-b)/Rb**3
        conditional=-alpha*t/R-l2*(t-b)/Rb
        volume=(a+l4)*(J11*J22-J12*J12)*conditional
        ret+=(-1)**(4-sum(e))*volume
    return ret/24

angular=0
for x,m,v,slope,curv in product(map(Q,("1/3","1/2","1","2")),range(1,6),
                                  map(Q,("1/3","3/8","2/5")),
                                  map(Q,("-2/3","4/5")), map(Q,("1","7/3"))):
    t,R=normal_chart(Q(m,80),x)
    tb,Rb=normal_chart(v,x)
    b=t-tb
    n,rb2=factor(x,t,b)
    assert rb2==Rb*Rb and R*R==x*x+t*t
    weight=n/Rb**3
    H=hessian_color(x,t,R,slope,curv)
    H1=[row[:] for row in H]
    H1[3][3]=Q(1) # Slot 1 shares actual third-coordinate hinge with slot 4.
    H2=hessian_color(x,t-b,Rb,slope,curv)
    H4=[[Q(int(i==j==3)) for j in range(4)] for i in range(4)]
    assert matrix_coeff([H1,H2,H,H4])==weight*curv>0
    assert joint_direct(x,t,b,R,Rb)==weight
    angular+=1
assert all(factor(1,t,2)[0]==0 for t in (0,Q(1,8),Q(1,2)))

# For linearly independent rays, build coordinate truth in arbitrary scales.
RAYS=((2,1,0),(1,2,0),(1,1,-1))
def comb(rs,cs):
    return tuple(sum(c*r[i] for c,r in zip(cs,rs)) for i in range(len(rs[0])))
secants=0
for rnum, inum, dr in product(product((0,2),repeat=3),product((0,1,3),repeat=3),
                             ((1,-1,0),(3,4,-3),(0,0,0))):
    r=comb(RAYS,rnum)
    w=comb(RAYS,inum)
    lift=(Q(-1,3),Q(2,5),Q(7,6))
    gm=tuple(l-wi for l,wi in zip(lift,w))
    gp=tuple(-l-wi for l,wi in zip(lift,w))
    d=comb(RAYS,dr)
    candidate=tuple(l+j for l,j in zip(lift,d))
    info=cert(RAYS,r,(0,0,0),(gm,(0,0,0),gp),z=candidate)
    assert info["face_indices"]==tuple(i for i,c in enumerate(rnum) if c)
    good=not any(c and not rn for c,rn in zip(inum,rnum))
    drift_good=not any(c and not rn for c,rn in zip(dr,rnum))
    assert info["tangent"]==good and info["contact"]==(good and drift_good)
    assert info["one_lift"]==(lift if good else None)
    assert info["release_direction"]==(None if good else tuple(-a for a in w))
    secants+=1

# Identical active phase values, different actual secants of the half disk.
for radius in [Q(1,8), Q(1,4), Q(1,2), Q(1)]:
    u=(0,0,0)
    left=(-radius**2,0)
    down=(0,-radius**2)
    rays=((1,0),(0,1))
    assert cert(rays,(1,0),u,(left,(0,0),left),radius,z=(0,0))["contact"]
    assert not cert(rays,(1,0),u,(down,(0,0),down),radius,z=(0,0))["contact"]
    x=Q(2)
    # Along y-direction with no s drift, the true phase stays x in first model.
    assert x-radius**2>0 and radius**2+x-radius**2==x
    # Second model's true support sqrt(x^2+radius^4) is strictly above x.
    assert x*x+radius**4>x*x
    assert cert(rays,(1,0),(radius**2,0,radius**2),(down,(0,0),down),radius)["tangent"] is False

# Whole-face release for the true half-disk x horizontal, E=+e2.
# All old G slopes have p2=0; the actual new slope is below, and the
# strict support gap is exact although it can go to zero quadratically.
for u in (Q(1,20),Q(1,10),Q(1,7),Q(1,5)):
    t0,R0=normal_chart(u,Q(1))
    assert cert(((1,0),(0,1)),(1,0),(0,0,0),
                ((0,-1),(0,0),(0,-1)))["release_direction"]==(0,-1)
    assert (1/R0)**2+(t0/R0)**2==1 and t0/R0<0
    assert 1/R0+t0*(t0/R0)==R0>1

# Three possibilities exhaust genuine phases in the two-trace obstruction.
for p1,p2 in ((1,0),(0,0),(Q(4,5),Q(-3,5)),(Q(-3,5),Q(-4,5))):
    assert p1*p1+p2*p2<=1 and p2<=0
    assert ((1-p1)==0,(-p2)==0)!=(True,False)

# Zero cone and span obstructions.
assert cert((),(0,0),(0,0,0),((1,0),(0,0),(-1,0)),z=(1,0))["contact"]
assert not cert((),(0,0),(0,0,0),((1,0),(0,0),(-1,0)),z=(1,1))["contact"]
try:
    cert(((1,0),(2,0)),(1,0),(0,0,0),((0,0),(0,0),(0,0)))
except ValueError:
    pass
else:
    raise AssertionError("dependent generating rays should fail")

print(f"#660: {angular} rational four-dimensional Hessian and true-fiber double checks; "
      f"{secants} cone secants; positive/opposite/phase controls: OK")
