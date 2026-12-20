"""#646: author replay of exact hinge localization, mass and opposite levels."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from cap_gauge_certificate import area,hull
from polyhedral_hinge_budget import colored_radius,planar_atoms


def mass(S,T):
    A,B=hull(S),hull(T)
    C=hull([(x+u,y+v) for (x,y),(u,v) in product(A,B)])
    return (area(C)-area(A)-area(B))/2


def general():
    rng=Random(646)
    count=0
    for i in range(80):
        P=[[(rng.randrange(-2,3),rng.randrange(-2,3)) for _ in range(2+i%4)]
           for _ in range(2)]
        th=[None if (i+j)%4==0 else Q(rng.randrange(-3,4),rng.randrange(1,4))
            for j in range(2)]
        bound=colored_radius(P,[None if k is None else abs(k) for k in th])
        atoms=planar_atoms(P,th)
        sides=[s if t is None else s+[(0,0)] for s,t in zip(P,th)]
        assert sum(atoms.values())==mass(*sides)
        assert all(w>0 for w in atoms.values())
        if bound is None:
            assert not atoms
        else:
            assert all(max(map(abs,z))<=bound for z in atoms)
        count+=1
    print(f"{count} rational mixed atom totals and uniform radius comparisons")


def opposing():
    P=[[(-1,1),(1,1)],[(-1,-1),(1,-1)]]
    for a in map(Q,[-1,-2,-5]):
        for b in map(Q,[-1,-2,-5]):
            assert planar_atoms(P,[a,b])=={(0,a):Q(1),(0,-b):Q(1)}
            assert colored_radius(P,[abs(a),abs(b)])==max(abs(a),abs(b))
    for e in (Q(1,2),Q(1,10),Q(1,100),Q(1,1000)):
        P=[[(1,0)],[(1,e)]]
        assert planar_atoms(P,[-1,1])=={(Q(-1),2/e):e/2}
        assert colored_radius(P,[1,1])==2/e
    rad=colored_radius([[(1,0,0)],[(0,1,0)],[(0,0,1)]],[1,2,3])
    assert rad==3
    print("9 opposite-left atom pairs, 4 ill-conditioned sharp radii, 1 three-slot radius")


if __name__=="__main__":
    general()
    opposing()

