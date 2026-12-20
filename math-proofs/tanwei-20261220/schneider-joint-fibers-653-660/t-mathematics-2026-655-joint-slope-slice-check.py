"""Author replay #655/A178: real slope atoms, Cantor shadows and normal cells."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from random import Random
from cap_gauge_certificate import hull, area
from curved_jump_ma import surface_density
from transverse_level_density import mixed_det
from affine_stratum_factor import mixed_poly_volume
from joint_slope_slice import (shift_terms, interval_shift_terms,
                               joint_section_2d,joint_area_by_sections)


def add(p,q):
    return tuple(a+b for a,b in zip(p,q))


def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])


def volume_polygon_weight(P,A,G):
    # Independent from lifting cells: triangulate a rational polygon
    # and integrate its affine scalar weight by vertex averaging.
    H=hull(P)
    if len(H)<3:
        return Q(0)
    o=H[0]
    f=lambda t:A+sum(a*b for a,b in zip(t,G))
    return sum(Q(abs(cross(o,u,v)),6)*(f(o)+f(u)+f(v)) for u,v in zip(H[1:],H[2:]))


def polygon_controls(rng):
    n=0; hit=0
    for _ in range(54):
        P=[tuple(sorted({(rng.randrange(4),rng.randrange(4)) for _ in range(rng.randrange(1,4))}))
           for i in range(3)]
        A=[rng.randrange(4) for _ in range(3)]
        G=(rng.randrange(1,4),rng.randrange(1,4))
        val=Q(0)
        for signs in product((0,1),repeat=3):
            K={(0,0)}
            for i,chosen in enumerate(signs):
                if chosen:
                    K={add(p,q) for p in K for q in P[i]}
            val+=(-1)**(3-sum(signs))*volume_polygon_weight(K,sum(a*s for a,s in zip(A,signs)),G)
        val/=6
        H=[[rng.randrange(10**9) for v in C] for C in P]
        pred=sum(w*(A[i]+sum(g*q for g,q in zip(G,v)))
                 for _,R,w in shift_terms(P,H) for i,v in R)
        assert pred==val>=0
        n+=1; hit+=bool(val)
    return n,hit


def interval_controls(rng):
    n=0
    for d in range(2,6):
        k=d-1
        for _ in range(6):
            b=[rng.randrange(4) for i in range(d)]
            G=tuple(tuple(rng.randrange(3) if i==j else 0 for j in range(k)) for i in range(k))
            A=[tuple(tuple(rng.randrange(4) if i==j else 0 for j in range(k)) for i in range(k)) for _ in b]
            B=[tuple(tuple(A[s][i][j]+b[s]*G[i][j] for j in range(k)) for i in range(k)) for s in range(d)]
            pred=sum(w*mixed_det([A[i] for i in J]+[G]*r) for r,J,w in interval_shift_terms(b))
            assert pred==surface_density(A,B,b)
            n+=1
    return n


def full_joint_atom(m2_case):
    # At y=0, a_i(y) and g_nu(y) are one-dimensional support functions.
    # Direct ambient slope polytopes vs terms on the lower-dimensional trace.
    P,A,G=m2_case
    shapes=[[(a+sum(s*t for s,t in zip(p,g)),)+tuple(p)
             for p in C for a,g in zip(a_i,G)] for C,a_i in zip(P,A)]
    exact=mixed_poly_volume(shapes)
    height=[tuple(j+2*i*j for j in range(len(C))) for i,C in enumerate(P)]
    R=shift_terms(P,height)
    predicted=sum(w*(A[j][1]-A[j][0]+sum(v[h]*(G[1][h]-G[0][h]) for h in range(2)))
                  for _,ordinary,w in R for j,v in ordinary)
    assert predicted==exact>0


def cantor_staircase():
    cnt=0
    for level in range(4):
        w=Q(1,2**level)
        # Distinct left/right copies: all g-stair atoms, then all a-stair atoms.
        g=a=Q(0)
        for where in ([0]*(2**level)+[1]*(2**level)):
            dg=w if where==0 else 0
            da=w if where==1 else 0
            K1=[(0,0),(g,1),(g+dg,1)]
            K2=[(a,0),(a+da,0),(a+2*g,2),(a+da+2*(g+dg),2)]
            M=[add(p,q) for p in K1 for q in K2]
            fiber=(joint_area_by_sections(M)-joint_area_by_sections(K1)-joint_area_by_sections(K2))/2
            assert fiber==mixed_poly_volume([K1,K2])==dg+Q(1,2)*da
            g+=dg
            a+=da
            cnt+=1
        assert g==a==1
    return cnt


def boundaries():
    T=lambda a:[(0,0),(1,0),(a,1)]
    A,B=T(Q(1,4)),T(Q(3,4))
    # At the same fixed vertical slope the horizontal fibers are different.
    assert joint_section_2d(A,Q(1,2))==(Q(1,8),Q(5,8))
    assert joint_section_2d(B,Q(1,2))==(Q(3,8),Q(7,8))
    assert joint_area_by_sections(A)==joint_area_by_sections(B)==Q(1,2)
    # Moving this original 2D atom along third-axis Cantor trace yields
    # different diffuse conditional masses, not removable by atom cleanup.
    for w in (Q(1),Q(1,4)):
        F=[(a,b,0) for a,b in A];G=[(a,b,0) for a,b in B];H=[(0,0,0),(0,0,w)]
        assert mixed_poly_volume([F,F,H])==w/6
        assert mixed_poly_volume([F,G,H])==w/4
    assert min((s-1)**2+(s+1)**2 for s in (-1,0,1))==2
    assert min((s-1)**2 for s in (-1,0,1))+min((s+1)**2 for s in (-1,0,1))==0

    full_joint_atom((
        [[(0,0),(1,0),(0,1)],[(0,0),(0,2)],[(0,0)]],
        [(0,1),(-1,2),(0,3)],[(0,-1),(1,1)]))
    full_joint_atom((
        [[(0,0),(2,0)],[(0,0),(1,3)],[(1,0)]],
        [(0,2),(0,1),(1,4)],[(0,0),(2,1)]))
    return 9


if __name__=="__main__":
    rng=Random(655178)
    print("PASS #655 A178:",polygon_controls(rng),"polygon integrals;",
          interval_controls(rng),"interval checks;",cantor_staircase(),
          "Cantor staircase atoms;",boundaries(),"joint/boundary controls")
