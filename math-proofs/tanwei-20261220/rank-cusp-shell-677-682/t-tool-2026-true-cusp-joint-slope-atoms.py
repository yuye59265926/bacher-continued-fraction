"""A202: exact projected zonotope cusp law and stable disk cap masses.

Inputs to projected_atom_square are (i) a nonzero rational normal defining
the *unit* physical hinge direction, (ii) two lists of rational R^3 segment
generators for centered zonotopes made of [-v,v], (iii) the jump measured
in the unit normal coordinate. Returns the square of the angular atom,
per unit t curvature. A physical hinge eta(raw_normal . xi) instead has
jump equal to |raw_normal| times the jump of eta on its scalar argument.

cap_atom_box gives mass in an open x,z rectangle per unit t curvature for
the separable two-disk model. Scale zero is the actual atom, not epsilon.
"""
from fractions import Fraction as F
from math import hypot


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def projected_atom_square(normal,A,B,jump=2):
    allv=[normal,*A,*B]
    if any(len(a)!=3 for a in allv):
        raise ValueError("three-dimensional vectors required")
    v=[list(map(F,a)) for a in allv]
    n=v[0]
    n2=dot(n,n)
    jump=F(jump)
    if not n2 or jump<0:
        raise ValueError("nonzero normal and nonnegative unit-normal jump required")
    a,b=v[1:1+len(A)],v[1+len(A):]
    z=sum(abs(dot(n,cross(u,w))) for u in a for w in b)
    return (jump*z/6)**2/n2


def slope_interval_mass(lo,hi,scale):
    """nu_scale((lo,hi)), with nu_0 = 2 delta_0 and stable same-tail formula."""
    if not lo<hi or scale<0:
        raise ValueError("proper open interval and nonnegative scale required")
    if scale==0:
        return 2.0 if lo<0<hi else 0.0
    if hi<=0:
        return slope_interval_mass(-hi,-lo,scale)
    u,v=hypot(lo,scale),hypot(hi,scale)
    if lo<0:
        return hi/v-lo/u
    return scale**2*(hi-lo)*(hi+lo)/((hi*u+lo*v)*u*v)


def cap_atom_box(x_interval,z_interval,a1,a2):
    return slope_interval_mass(*x_interval,a1)*slope_interval_mass(*z_interval,a2)/12


if __name__=="__main__":
    A=((1,1,0),(0,1,0))
    same=((0,1,-1),(0,1,0))
    reflect=((0,1,1),(0,1,0))
    assert projected_atom_square((1,0,1),A,same)==F(2,9)
    assert projected_atom_square((1,0,1),A,reflect)==F(8,9)
    assert projected_atom_square((1,0,0),[(1,0,0)],[(0,1,0)])==0
    assert cap_atom_box((-1,1),(-1,1),0,0)==1/3
    assert cap_atom_box((0,1),(-1,1),0,0)==0
    print("A202: exact joint atom and two-scale/cap controls pass")
