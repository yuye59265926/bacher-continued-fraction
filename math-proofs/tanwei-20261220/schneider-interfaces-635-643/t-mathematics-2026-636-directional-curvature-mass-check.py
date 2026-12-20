"""Author replay: QR order, interval floors, and exact square masses."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial
from random import Random
from directional_curvature_mass import (directional_mass_bound_sq,
    orthogonal_residual_sq, window_mass, window_kappa, window_square_mass)


def verify():
    random=Random(636)
    orders=0
    for d in range(2,6):
        for _ in range(15):
            V=[[Q(random.randrange(-5,6),5) for i in range(d)] for j in range(d)]
            exp=[random.randrange(2,7) for i in range(d)]
            b=directional_mass_bound_sq(V,exp,[1]*d)
            for O in permutations(range(d)):
                assert b["mass_lower_sq"] >= directional_mass_bound_sq(V,exp,[1]*d,order=O)["mass_lower_sq"]
                orders+=1
    assert orthogonal_residual_sq([[1,1],[1,1]])==(2,0)

    intervals=0
    for dim,slot,p,t in product((2,3,5),(0,1),(2,3,5),(Q(1,8),Q(1,27),Q(1,101))):
        k=window_kappa(dim,p)
        for _ in range(17):
            a=Q(random.randrange(-100,100),101)
            b=Q(random.randrange(-100,100),101)
            a,b=min(a,b),max(a,b)
            assert window_mass(a,b,slot,dim,t,p)>=k*(b-a)**(p-1)
            intervals+=1

    squares=0
    for t,p in product((Q(1,8),Q(1,28),Q(1,73),Q(1,179)),
                       ((2,2),(2,4),(3,5),(5,5),(5,2))):
        s,c=2*t/(1+t*t),(1-t*t)/(1+t*t)
        V=((1,0),(c,s))
        mass=window_square_mass(V,t,p)
        QR=directional_mass_bound_sq(V,p,[window_kappa(2,u) for u in p])
        assert mass>0 and mass*mass>=QR["mass_lower_sq"]
        # On this square every z1,z2 pair stays within 3t, less than the
        # 7t distance between the two families of active windows.
        assert 1-c+s<=3*t
        # area(L square)=4*s and max density product is <=2*t^(min(p)-2).
        assert mass <= 4*s*s*t**(min(p)-2)
        squares+=1
    # Orthogonal fully flat phase at small interval; p=2 ordinary product.
    A=window_square_mass(((1,0),(0,1)),Q(1,12),(2,2),Q(1,3))
    assert A==window_mass(Q(-1,3),Q(1,3),0,2,Q(1,12),2)*window_mass(Q(-1,3),Q(1,3),1,2,Q(1,12),2)/2
    return orders,intervals,squares

if __name__=="__main__":
    print("author replay: exhaustive orders, interval certificates, exact polygon controls =",verify())
