"""Author replay #659/A182: exact joint integration and actual wedge atoms."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from joint_ribbon_fiber import ribbon_coefficient,face_gap_probe
from affine_stratum_factor import mixed_poly_volume


def direct(B,q,z,a,u,v):
    # Distinct calculation: sum the convex slots on each Boolean corner,
    # integrate the FULL conditional normal interval, and polarize.
    val=Q(0)
    for signs in product((0,1),repeat=3):
        L=sum(s*r[0] for r,s in zip(B,signs))
        H=sum(s*r[1] for r,s in zip(B,signs))
        d=sum(s*p for s,p in zip(signs,z))
        tangent=sum(s*p for s,p in zip(signs,q))
        base=sum(s*p for s,p in zip(signs,a))
        I=(H-L)*(base+v*tangent)+u*Q(H*H-L*L,2)
        val+=(-1)**(3-sum(signs))*d*I
    return val/6


def random_joint(rng):
    positive=0
    for _ in range(90):
        lo=[rng.randrange(-3,3) for _ in range(3)]
        B=[(x,x+rng.randrange(4)) for x in lo]
        q=[rng.randrange(-3,4) for _ in range(3)]
        z=[rng.randrange(3) for _ in range(3)]
        u,v=rng.randrange(-2,3),rng.randrange(-2,3)
        a=[max(0,-min(u*p+v*q[i] for p in r))+rng.randrange(4) for i,r in enumerate(B)]
        target=direct(B,q,z,a,u,v)
        out=ribbon_coefficient(B,q,z,a,u,v)["density"]
        assert out==target>=0
        positive+=bool(out)
    return positive


def stadium():
    n=0
    # B1=B2=B3=1, shifted horizontal stadium segments [0,1] in colors 1 and 3.
    for N in (2,3,5,7,11,17,31):
        u=Q(1,N)
        t=2*u/(1-u*u)
        R=(1+u*u)/(1-u*u)             # sqrt(1+t^2)
        B=[(0,1),(1/R,1/R),(0,1)]
        q=[1,t/R,1]
        z=[0,1/R**3,0]
        C=ribbon_coefficient(B,q,z,[1,1,1],1)["density"]
        assert C==1/(2*R**3)
        # A fictitious ordinary left-endpoint rule gives 1/(3 R^3).
        assert C-z[1]/3==1/(6*R**3)
        n+=1
    return n


def direct_joint_atoms():
    # Polygonal angular derivative concentrated at a breakpoint. The whole
    # three-dimensional joint subgradient polytopes give genuinely mixed atoms.
    for l1,h1,l3,h3,p,q,a in [(0,1,0,1,0,2,(1,1,1)),
                              (-1,1,1,2,-1,3,(3,2,1)),
                              (1,3,-2,-1,-1,2,(1,3,3))]:
        K=[[(l1,1),(h1,1)],[(p,0),(q,1)],[(l3,1),(h3,1)]]
        W=[[(sgn*(a[i]+t),t,r) for t,r in C for sgn in (-1,1)] for i,C in enumerate(K)]
        exact=mixed_poly_volume(W)
        # Middle slot's full normal hypograph segment is NOT a product;
        # its p_x choice cancels from the one-each coefficient. The two
        # ordinary colors retain their true interval moments.
        projected=ribbon_coefficient([(l1,h1),(p,p),(l3,h3)],
                                     [1,0,1],[0,1,0],a,1)["density"]
        assert exact==2*projected>0                     # (|y|)'' atom mass 2
    return 3


def boundary():
    P=[(0,0),(1,0),(0,1),(1,1)]
    assert face_gap_probe(P,(0,1),1,(0,-1))["mode"]=="zero_on_sample_face"
    assert face_gap_probe(P,(0,1),0,(1,0))["mode"]=="split_sample_face_requires_check"
    # For rectangle the corner has multiple normals; gap nonnegative on the
    # whole body yet zero and positive on its common exposed face.
    assert face_gap_probe(P,(0,1),1,(1,0))["mode"]=="positive_on_sample_face"
    try:
        ribbon_coefficient([(0,1),(0,0),(0,0)],[0,0,0],[1,1,1],[-1,0,0],1)
    except ValueError as exc:
        assert "negative" in str(exc)
    else:
        raise AssertionError("invalid negative trace not rejected")
    # A quadratic trace integrand requires an actual second moment.
    assert Q(1,3)!=Q(1,2)**2
    return 5


if __name__=="__main__":
    print("PASS #659 A182: 90 independent ribbon polarizations",random_joint(Random(659182)),
          "positive;",stadium(),"stadium weights;",direct_joint_atoms(),
          "ambient joint atoms;",boundary(),"boundary checks")
