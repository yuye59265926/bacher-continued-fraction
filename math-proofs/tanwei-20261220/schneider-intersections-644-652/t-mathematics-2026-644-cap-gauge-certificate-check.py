"""#644: author rational mixed-volume, cap and phase-profile controls."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial,prod
from random import Random
from cap_gauge_certificate import cap_certificate,polygon_data,box_data


def box_tests():
    rng=Random(644)
    count=0
    for n in range(2,7):
        for repeat in range(20):
            M=[[rng.randrange(4) for j in range(n)] for i in range(n)]
            w=[Q(rng.randrange(1,6),rng.randrange(1,7)) for _ in range(n)]
            data=box_data(M,w)
            expected=0
            for k in range(1,n+1):
                for S in combinations(range(n),k):
                    expected+=(-1)**(n-k)*prod(sum(M[i][j] for i in S)
                                                for j in range(n))
            assert data["mixed_volume"]==Q(expected,factorial(n))
            assert data["weighted_volume"]==prod(sum(w[i]*M[i][j] for i in range(n))
                                                   for j in range(n))
            count+=1
    d=4
    L=box_data([[int(i==j) for j in range(d)] for i in range(d)],[1]*d)
    V=L["mixed_volume"]
    for path_r in [Q(1,16),Q(1,8),Q(1,5),Q(1,3)]:
        epsilon=Q(1,32)
        tau=path_r*epsilon*L["inner_radius"]/d
        p=[2,3,5,6]
        a=[m*tau**(m-1) for m in p]
        cert=cap_certificate(V,1,[1]*d,a,[tau]*d,Q(1,2),epsilon)
        assert cert["radius"]==path_r and cert["mass_lower"]>0
        # True mass in [0,R/d]^d via product of one-sided derivative gains,
        # which is already in the certified Euclidean ball.
        actual_cube=prod(m*(path_r/d)**(m-1) for m in p)/factorial(d)
        assert cert["mass_lower"]<=actual_cube
    print(f"{count} exact mixed boxes and 4 unequal-degree cap controls")


def flat_polygon_tests():
    A=[(0,0),(1,0),(0,1)]
    B=[(0,0),(2,0),(0,1)]
    data=polygon_data([A,B],[1,1],[Q(1,2),Q(1,2)],Q(1,2))
    assert data=={"mixed_volume":Q(1),"weighted_volume":Q(7,2),"inner_radius":Q(1,2)}
    for m in range(1,13):
        # exp(-m^2)>3^(-m^2), so tau=1/m is a valid cap-reaching radius.
        a=Q(1,3**(m*m))
        r=cap_certificate(1,Q(7,2),[1,1],[a,a],[Q(1,m)]*2,Q(1,2),Q(1,8))
        assert r["radius"]==Q(32,m)
        assert r["mass_lower"]==Q(151,256)*a*a
    try:
        polygon_data([A,B],[1,1],[Q(1,2),Q(1,2)],Q(3,5))
    except ValueError:
        pass
    else:
        raise AssertionError("not a contained ball")
    # Mixed planar rank-1 segments.
    data=polygon_data([[(0,0),(2,0)],[(0,0),(0,3)]],[2,3],[2,Q(9,2)],2)
    assert data=={"mixed_volume":Q(3),"weighted_volume":Q(36),"inner_radius":Q(2)}
    print("12 infinite-flat cap radii, 1 degenerate planar mix, 1 invalid inball rejection")


if __name__=="__main__":
    box_tests()
    flat_polygon_tests()

