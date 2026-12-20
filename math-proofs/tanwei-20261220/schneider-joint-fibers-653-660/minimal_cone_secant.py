"""Minimal touching-cone secants, exact arithmetic (Tanwei A183).

The caller must supply the complete active face normal cone as linearly
independent rays and establish convexity for every phase in P. This is a
certificate for one given secant, not a search over radii and not a
non-simplicial cone solver.
"""
from fractions import Fraction as Q

def _vec(values):
    return tuple(Q(x) for x in values)

def _coordinates(rays, vector):
    """Return coordinates in independent columns, or None outside their span."""
    n, m = len(rays), len(vector)
    if any(len(ray) != m for ray in rays):
        raise ValueError("dimension mismatch")
    table = [[rays[j][i] for j in range(n)]+[vector[i]] for i in range(m)]
    for j in range(n):
        pivot = next((i for i in range(j,m) if table[i][j]), None)
        if pivot is None:
            raise ValueError("cone generators must be linearly independent")
        table[pivot], table[j] = table[j], table[pivot]
        d = table[j][j]
        table[j] = [x/d for x in table[j]]
        for i in range(m):
            if i != j and table[i][j]:
                d = table[i][j]
                table[i] = [x-d*y for x,y in zip(table[i],table[j])]
    if any(table[i][-1] for i in range(n,m)):
        return None
    return tuple(table[j][-1] for j in range(n))

def simplicial_contact_secant(rays, r, u_values, g_values, radius=1, z=None):
    """Rational certificate (u_values, g_values ordered minus, middle, plus).

    tangent=True certifies a real lift on some possibly shorter segment.
    contact additionally checks the prescribed z (None when z not given).
    A failing radius is not a proof that all shorter radii fail. When the
    reference trace is flat and the residual misses the minimal face,
    release_direction is a guaranteed outward direction in normal space.
    """
    rays, r = tuple(_vec(ray) for ray in rays), _vec(r)
    if not r:
        raise ValueError("positive normal ambient dimension required")
    gm, g0, gp = map(_vec,g_values)
    um, u0, up = _vec(u_values)
    radius = Q(radius)
    if radius <= 0 or not (len(gm)==len(g0)==len(gp)==len(r)):
        raise ValueError("invalid radius/dimension")
    r_coord = _coordinates(rays,r)
    if r_coord is None or any(x<0 for x in r_coord):
        raise ValueError("r not in given normal cone")
    face = tuple(i for i,c in enumerate(r_coord) if c>0)
    face_rays = tuple(rays[i] for i in face)
    gap = (um+up)/2-u0
    residual = tuple(c-(a+b)/2 for a,c,b in zip(gm,g0,gp))
    if gap<0:
        raise ValueError("reference trace is not convex on supplied secant")
    if gap==0:
        res_coord = _coordinates(rays,residual)
        if res_coord is None or any(x<0 for x in res_coord):
            raise ValueError("flat phase and residual violate input convexity/cone")
        face_pass = all(res_coord[i]==0 for i in range(len(rays)) if i not in face)
    else:
        face_pass = False
    tangent = gap==0 and face_pass
    lift = tuple((a-b)/(2*radius) for a,b in zip(gm,gp))
    drift_pass = None
    if z is not None:
        z = _vec(z)
        if len(z)!=len(r):
            raise ValueError("bad normal drift dimension")
        drift_pass = _coordinates(face_rays,tuple(a-b for a,b in zip(z,lift))) is not None
    return {"face_indices":face,"gap":gap,"negative_shift_gap":residual,
            "tangent":tangent, "one_lift":lift if tangent else None,
            "release_direction":tuple(-x for x in residual) if gap==0 and not face_pass else None,
            "contact":None if z is None else tangent and drift_pass}

def rounded_seam_factor(x,t,b):
    """#660 density weight = numerator / radius_b_squared**(3/2), exactly."""
    x,t,b = Q(x),Q(t),Q(b)
    if x<=0 or b<=0 or abs(t)>=min(b,Q(1)):
        raise ValueError("outside the specified local angular chart")
    rb2 = x*x+(t-b)**2
    weight = -min(t, Q(0))*x*x*b*b/(12*(x*x+t*t)**2)
    return weight, rb2

if __name__ == "__main__":
    rays = ((1,0),(0,1))
    assert simplicial_contact_secant(rays,(1,0),(0,0,0),((-1,0),(0,0),(-1,0)))["tangent"]
    assert not simplicial_contact_secant(rays,(1,0),(0,0,0),((0,-1),(0,0),(0,-1)))["tangent"]
    assert rounded_seam_factor(1,0,1)==(0,2)
    print("A183 minimal reversible examples: OK")
