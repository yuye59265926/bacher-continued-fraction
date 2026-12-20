"""Author replay #656/A179: rational shifted fan sites and rough contact mass."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from analytic_seam_contact import rank
from shifted_normal_fan import candidate_sites,active_fans,contact_partition
from joint_slope_slice import shift_terms
from affine_stratum_factor import mixed_poly_volume
from transverse_level_density import level_density


def add(u,v):
    return tuple(x+y for x,y in zip(u,v))


def sub(u,v):
    return tuple(x-y for x,y in zip(u,v))


def dot(u,v):
    return sum(x*y for x,y in zip(u,v))


def diag(*xs):
    return tuple(tuple(xs[i] if i==j else 0 for j in range(len(xs)))
                 for i in range(len(xs)))


def contact_controls(rng):
    n=pos=0
    for k in (1,2,3):
        m=2
        d=k+m
        for _ in range(20):
            P=[tuple({tuple(rng.randrange(-2,3) for _ in range(m))
                      for j in range(rng.randrange(1,4))}) for i in range(d)]
            T=[tuple(tuple(rng.randrange(-1,2) for _ in range(k))
                     for j in range(rng.randrange(3))) for i in range(d)]
            B=[tuple(rng.randrange(-2,3) for _ in range(m)) for j in range(k)]
            # Independent whole ambient transversal after an oblique shear.
            data=[]
            for p,t in zip(P,T):
                C=[u+(0,0) for u in t]
                for v in p[1:]:
                    e=sub(v,p[0])
                    C.append(tuple(dot(b,e) for b in B)+e)
                data.append(C)
            direct=any(rank(C,d)==d for C in product(*data))
            C=contact_partition(P,T,k)
            assert bool(C)==direct
            if C:
                assert len(C["normal_slots"])==m and len(C["tangent_slots"])==k
                assert rank([sub(v,u) for u,v in C["normal_edges"]],m)==m
                assert rank(C["tangent_reps"],k)==k
                pos+=1
            n+=1
    return n,pos


def axis_fans(rng):
    # Independently known sites: all intersections of the two perpendicular
    # families, regardless of differing nonzero signed slope increments.
    cnt=0
    for m0 in range(32):
        ax=sorted({rng.randrange(-5,6) for _ in range(3)})
        ay=sorted({rng.randrange(-5,6) for _ in range(3)})
        data=[]
        for i,R in enumerate((ax,ay)):
            for x in R:
                slope=rng.choice((-3,-2,1,2))
                p=tuple(slope*int(i==j) for j in range(2))
                data.append([((0,0),0),(p,-x*slope)])
        sites=candidate_sites(data,2)
        assert set(sites)==set(product(ax,ay))
        assert all(x["normal_allocations"] for x in sites.values())
        cnt+=1
    return cnt


def structured():
    z=(0,0); e=(1,0); f=(0,1)
    fans=[[(z,0),(e,0)],[(z,0),(f,0)],[(z,0),(e,-1)],[(z,0),(f,-1)]]
    sites=candidate_sites(fans,2)
    weights={}
    for w,X in sites.items():
        P=X["active"]
        assert len(X["normal_allocations"])==1
        H=[[0]*len(C) for C in P]
        # Each base trace is g1 or g2, then add the active p times g.
        # MA_2 of two separated trace primitives contributes 1/2.
        c=sum(v*Q(1,2)*prod_one(1+p[i%2] for i,p in J)
              for I,J,v in shift_terms(P,H))
        weights[w]=c
    assert weights=={(0,0):Q(1,24),(0,1):Q(1,12),(1,0):Q(1,12),(1,1):Q(1,6)}

    # An oblique shifted meeting at (1,0), differing slopes have determinant 3.
    F=[[(z,0),((1,1),-1)],[(z,0),((2,-1),-2)],[(z,0)]]
    L=candidate_sites(F,2)
    assert set(L)=={(1,0)}
    assert sum(v for _,_,v in shift_terms(L[(1,0)]["active"],[[0,0],[0,0],[0]]))==Q(1,2)

    # Collectively full rank but impossible to use one jump from each color.
    H=candidate_sites([[(z,0),(e,0),(f,0)],[(z,0)],[(z,0)]],2)
    assert set(H)=={(0,0)} and not H[(0,0)]["normal_allocations"]

    # g=(-|y|,2|y|), not componentwise convex; every active trace phase
    # 4|y|+p.g is convex. True joint 3D atom, not a virtual Hessian estimate.
    P=[(z,e),(z,f),((-1,-1),(1,1))]
    K=[[(sign*(4-p[0]+2*p[1]),)+p for p in C for sign in (-1,1)] for C in P]
    assert mixed_poly_volume(K)==7
    B=shift_terms(P,[[0,37],[1,16],[43,101]])
    assert sum(w*2*(4-p[0]+2*p[1]) for _,I,w in B for _,p in I)==7

    # Off-center disk at a shifted independent hinge: freezing the exposed
    # singleton gives false affine directions. Actual smooth seam density.
    assert Q(5,4)**2==1+Q(3,4)**2
    assert level_density([(1,0,0),(0,0,1)],[(0,1,0)],
                         [diag(1,0,0),diag(0,0,Q(64,125))])["density"]==Q(32,375)

    # Same two marginals off the common-shift class, different joint Cantor mass.
    P=[(0,0,0),(1,0,0),(Q(1,4),1,0)]
    R=[(0,0,0),(1,0,0),(Q(3,4),1,0)]
    T=[(0,0,0),(0,0,Q(1,7))]
    assert mixed_poly_volume([P,P,T])==Q(1,42)
    assert mixed_poly_volume([P,R,T])==Q(1,28)
    return 10


def prod_one(x):
    r=Q(1)
    for v in x:
        r*=v
    return r


if __name__=="__main__":
    rng=Random(656179)
    print("PASS #656 A179:",contact_controls(rng),"true contact transversal checks;",
          axis_fans(rng),"site arrangements;",structured(),"structured rough/boundary checks")
