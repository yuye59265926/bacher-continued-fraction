"""Author replay #654/A177: exact full-dimensional atoms vs factorization."""
from fractions import Fraction as Q
from math import factorial
from random import Random
from affine_stratum_factor import (affine_factor,mixed_poly_volume,
                                    normal_segment_witness,volume_points)
from curved_jump_ma import surface_density


def pad(P,k):
    return [tuple([0]*k)+tuple(v) for v in P]


def random_checks(rng):
    groups={1:[0,0],2:[0,0]}
    for m in groups:
        k=3-m
        for trial in range(24):
            K=[tuple({tuple(rng.randrange(-2,3) for _ in range(m))
                      for j in range(2+(trial%3==0))}) for i in range(m)]
            G=[tuple({tuple(rng.randrange(-2,3) for _ in range(3))
                      for j in range(2+(trial%2==0))}) for i in range(k)]
            left=mixed_poly_volume([pad(C,k) for C in K]+G)
            right=affine_factor(K,k)*mixed_poly_volume([[p[:k] for p in C] for C in G])
            assert left==right
            W=normal_segment_witness(K,k)
            assert bool(W)==bool(affine_factor(K,k))
            if W:
                assert 0<W["lower"]<=affine_factor(K,k)
            groups[m][0]+=1
            groups[m][1]+=bool(left)
    assert all(n[1] for n in groups.values())
    return groups


def staircase():
    # Square provides the same full vertical width as a unit disk. Rather
    # than approximating the original convex functions, check directly
    # the exact atoms of rational measures converging to the Cantor law.
    P=[(-1,-1),(-1,1),(1,1),(1,-1)]
    S=[(0,0),(1,0)]
    assert affine_factor([P,S],1)==Q(1,3)
    cnt=0
    for level in range(4):
        w=Q(1,2**level)
        prefix=Q(0)
        masses=[]
        for j in range(2**level):
            # Trace slope jumps by w. Its full segment in (y,s1,s2)
            # is tilted, so this is not a product subgradient set.
            Qg=[(prefix,0,prefix),(prefix+w,0,prefix+w)]
            c=mixed_poly_volume([pad(P,1),pad(S,1),Qg])
            assert c==w/3
            masses.append(c)
            prefix+=w
            cnt+=1
        assert sum(masses)==Q(1,3) and prefix==1
    return cnt


def boundary_and_volume():
    assert volume_points([(0,0,0),(1,0,0),(0,1,0),(0,0,1)],3)==Q(1,6)
    assert volume_points([(0,0,0),(0,0,1),(1,0,0),(1,0,1),(0,1,0),(0,1,1)],3)==Q(1,2)
    assert volume_points([(0,0,0),(1,0,0),(1,1,0),(0,1,0)],3)==0

    # Same traces y_+ and same normal projection at EVERY point of E,
    # different q-t coupling at 0; the two atoms really differ.
    def K(a):
        return [(0,0),(1,0),(a,1)]
    A,B=K(Q(1,4)),K(Q(3,4))
    assert mixed_poly_volume([A,A])==Q(1,2)
    assert mixed_poly_volume([A,B])==Q(3,4)
    # If the trace is curved but constantly zero, the true tangent
    # Hess block can be nonzero (the graph rather than the trace bends).
    Z=((0,),); I=((1,),)
    assert surface_density([Z,Z],[I,I],[1,1])==Q(1,2)
    # Flat graph, distinguished f has nonaffine trace; swapped role term.
    assert surface_density([I,Z],[I,Z],[1,1])==Q(1,2)

    # A factor in dimension beyond the hull-volume implementation:
    P=[[(0,)*5,tuple(int(i==j) for j in range(5))] for i in range(5)]
    assert affine_factor(P,2)==Q(2,factorial(7))
    assert normal_segment_witness(P,2)["lower"]==Q(2,factorial(7))
    return 8


if __name__=="__main__":
    print("PASS #654 A177:",random_checks(Random(654177)),"ambient-factor atom checks by codim;",
          staircase(),"rational Cantor staircase atoms;",
          boundary_and_volume(),"volume/shape/obstruction controls")
