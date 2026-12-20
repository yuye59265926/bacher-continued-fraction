"""Author replay #657/A180: actual angular factors and center-route checks."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from analytic_seam_contact import rank
from affine_stratum_factor import mixed_poly_volume
from offset_angular_lift import sphere_angular_hess,center_route,angular_factors


def e(n,i):
    return tuple(int(i==j) for j in range(n))


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),0)


def span_at(r):
    m=len(r)
    if not any(r):
        return [e(m,j) for j in range(m)]
    s=dot(r,r)
    return [tuple(s*int(i==j)-r[i]*r[j] for j in range(m)) for i in range(m)]


def random_routes(rng):
    n=yes=0
    modes={}
    for k,m in product(range(3),(2,3,4)):
        d=k+m
        for _ in range(10):
            R=[tuple(rng.choice((0,0,0,1,-1)) for j in range(m)) if rng.randrange(3)
               else (0,)*m for i in range(d)]
            T=[tuple(tuple(rng.randrange(-1,2) for j in range(k))
                     for p in range(rng.randrange(2+k))) for i in range(d)]
            Z=[i for i,r in enumerate(R) if not any(r)]
            V=[tuple(v+(0,)*m for v in T[i])+tuple((0,)*k+v for v in span_at(R[i]))
               for i in range(d)]
            independent=any(rank(ps,d)==d for ps in product(*V))
            res=center_route(Z,R,T,k)
            mode=res["mode"]
            modes[mode]=modes.get(mode,0)+1
            assert (mode!="not_extreme_in_model")==independent
            if independent:
                I,J=res["normal_slots"],res["tangent_slots"]
                assert any(rank(p,m)==m for p in product(*(span_at(R[i]) for i in I)))
                assert any(rank(p,k)==k for p in product(*(T[j] for j in J)))
                yes+=1
            n+=1
    return n,yes,modes


def branch_controls():
    Z=(0,0);X=(1,0);Y=(0,1)
    T=[(X,),(Y,),(),()]
    assert center_route([0,1,2],[Z,Z,Z,X],T,2,(2,3))["mode"]=="affine_trace_reduction"
    T[3]=(X,)
    C=center_route([0,1,2],[Z,Z,Z,X],T,2,(2,3))
    assert C["mode"]=="swap_sheet" and C["normal_slots"]==(0,2)
    T=[(X,),(Y,),(X,),()]
    C=center_route([0,1],[Z,Z,X,Y],T,2,(2,3))
    assert C["mode"]=="swap_angular" and C["normal_slots"]==(0,3)
    assert center_route([0,1],[Z,Z,X,Y],[(),(),(X,),(Y,)],2,(0,1))["mode"]=="center_sheet"
    assert center_route([0,1],[Z,Z,X,Y],[(X,),(),(Y,),()],2,(1,3))["mode"]=="angular"
    assert center_route([0,1,2],[Z,Z,Z],[(),(),()],1)["mode"]=="not_extreme_in_model"
    return 6


def angular_controls():
    A=sphere_angular_hess((0,Q(3,4)),Q(3,4))
    B=sphere_angular_hess((-1,Q(3,4)),Q(5,4))
    C=sphere_angular_hess((0,Q(7,4)),Q(7,4))
    coeff=angular_factors([A,B,C],1)
    assert coeff[(0,1)]==Q(128,1125)
    assert coeff[(0,2)]==0
    # Freezing all exposed singleton slopes gives zero angular blocks.
    O=((0,0),(0,0))
    assert all(not p for p in angular_factors([O,O,O],1).values())

    # Hard center route: offcenter trace affine right at w=0, one offcenter
    # must be angular normal. Use Pythagorean points tending to the center.
    for n in (2,3,5,7,11,19,31):
        u=Q(1,n)
        t=2*u/(1-u*u)
        L=(1+u*u)/(1-u*u)
        A=sphere_angular_hess((0,t),t)
        B=sphere_angular_hess((1,t),L)
        D=angular_factors([A,A,A,B],2)[(2,3)]
        # k=2 selected rough trace MA = (nu1 tensor nu2)/2.
        assert D/2==1/(24*t*L**3)
        assert dot(B[0],(1,t))==dot(B[1],(1,t))==0

    # Preserve the earlier joint-marginal obstruction outside this class.
    U=[(0,0,0),(1,0,0),(Q(1,4),1,0)]
    V=[(0,0,0),(1,0,0),(Q(3,4),1,0)]
    atom=[(0,0,0),(0,0,Q(1,5))]
    assert mixed_poly_volume([U,U,atom])==Q(1,30)
    assert mixed_poly_volume([U,V,atom])==Q(1,20)
    return 11


if __name__=="__main__":
    print("PASS #657 A180:",random_routes(Random(657180)),"global normal/tangent comparisons;",
          branch_controls(),"center route controls;",angular_controls(),"angular/joint controls")
