"""Author replay #658/A181: exact discrete angle atoms and sharp boundaries."""
from fractions import Fraction as Q
from random import Random
from affine_stratum_factor import mixed_poly_volume
from offset_angular_lift import sphere_angular_hess,angular_factors
from singular_angular_atoms import (zonotope_mixed_atoms,zonotope_subgradient,
                                    radial_support_kind)


def direct_atoms(rng):
    comparisons=0
    centers_merged=0
    for j in range(44):
        a=(0,0)
        b=(0,0) if j%9==0 else (1,(j%3)-1)
        P=[]
        for i in range(2):
            V=[]
            for k in range(1+(j+i)%4):
                u=(rng.randrange(-3,4),rng.randrange(-3,4))
                if not any(u):
                    u=(1,0)
                V.append((u,Q(rng.randrange(5),rng.randrange(1,5))))
            P.append(V)
        W=zonotope_mixed_atoms(a,P[0],b,P[1])
        for x,w in W.items():
            C=zonotope_subgradient(a,P[0],x)
            D=zonotope_subgradient(b,P[1],x)
            assert mixed_poly_volume([C,D])==w>0
            comparisons+=1
        if a==b:
            assert set(W).issubset({a})
            centers_merged+=1
    return comparisons,centers_merged


def rough_product():
    # Finite rational direction shadows: atoms run across both normal half-planes.
    a,b=(0,0),(1,0)
    N=0
    for i in (Q(-3,4),Q(1,7),Q(7,5)):
        for j in (Q(-2,3),Q(3,4),Q(1,5)):
            x=(i,j)
            P=[(x,1)]
            Qs=[((i-1,j),1)]
            A=zonotope_mixed_atoms(a,P,b,Qs)
            assert A=={x:abs(j)/8}
            C=[(0,)+v for v in zonotope_subgradient(a,P,x)]
            D=[(0,)+v for v in zonotope_subgradient(b,Qs,x)]
            w=Q(1,5)
            assert mixed_poly_volume([C,D,[(0,0,0),(w,0,0)]])==w*abs(j)/24
            N+=1
    return N


def boundaries():
    # Lens body is strictly convex (h is C1 off 0), but its upper point has
    # a true open cone of outward normals. Both shifted supports here are
    # exactly affine on an open set although both norm comparator angles
    # would yield a strictly positive block.
    r=Q(7,24)
    L=Q(25,24)
    aa,bb=Q(3,5),Q(4,5)
    c=(Q(1,1)/bb+r/aa)/2
    d=(Q(1,1)/bb-r/aa)/2
    assert c>0 and d>0 and (aa*(c-d),bb*(c+d))==(r,1)
    M=sphere_angular_hess((r,1),L)
    N=sphere_angular_hess((-r,1),L)
    assert angular_factors([M,N],0)[(0,1)]==2*r*r/L**6>0
    # Parallel-direction finite shadow yields no artificial intersection atom.
    assert zonotope_mixed_atoms((0,0),[((1,0),1)],(0,1),[((2,0),1)])=={}
    # Pure radial support arithmetic is a promised-model theorem, no inference
    # from the finite angle shadows (which can have cones like the lens).
    assert radial_support_kind([(0,0),(1,0)])["mode"]=="full_space"
    assert radial_support_kind([(0,0,0)]*3)==dict(mode="singleton",point=(0,0,0))
    return 5


if __name__=="__main__":
    print("PASS #658 A181: 44 discrete inputs",direct_atoms(Random(658181)),
          "(exact joint atoms, common-pole inputs);",rough_product(),
          "tangent-product atoms;",boundaries(),"support/degeneracy controls")
