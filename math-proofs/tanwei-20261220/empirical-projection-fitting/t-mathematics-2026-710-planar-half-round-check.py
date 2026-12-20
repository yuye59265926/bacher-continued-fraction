"""Exact replay of planar half-rounding and the affine-rank countercontrol."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from itertools import product
from pathlib import Path
import random
import sys
try:
    import t_tool_2026_planar_half_round as t
except ModuleNotFoundError:
    name="t_tool_2026_planar_half_round"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-planar-half-round.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def main():
    X=((0,0),(5,0),(0,4),(1,1))
    C=t.half_pairs(X)
    assert len(C)==3 and sorted(z.probability for z in C)==[F(9,40),F(3,8),F(2,5)]
    assert {z.endpoints for z in C}=={((0,0),(F(20,9),F(20,9))),
                                      ((5,0),(0,F(5,4))),
                                      ((0,4),(F(4,3),0))}
    Q=((0,0),(3,0),(4,4),(-1,3))
    assert {frozenset(z.endpoints) for z in t.half_pairs(Q)}=={frozenset(((0,0),(4,4))),frozenset(((3,0),(-1,3)))}
    # Diverse actual convex shapes incl ties, repeated points and collapse.
    rng=random.Random(710)
    packets=[X,Q,((0,0),(3,0),(0,4),(0,0)),
             ((0,0),(3,0),(0,4),(1,0)),((0,0),(2,2),(2,2),(5,5)),
             ((1,2),)*4]
    packets += [tuple((rng.randrange(-3,4),rng.randrange(-3,4)) for _ in range(4))
                for _ in range(80)]
    n=0
    for sites in packets:
        Y=tuple((F(x),F(y),F(3*x-7*y+2)) for x,y in sites)
        M=t.half_pairs(Y)
        for u,v,w in product(range(-2,3),repeat=3):
            assert t.row_check(Y,M,(u,v,w))
            n+=1
    m=0
    for N in (2,3,4,5,6,11):
        rem=N-2
        for shape in (X,Q,packets[2],packets[3]):
            split=[0,0,0,0]
            for _ in range(rem):
                split[rng.randrange(4)]+=1
            W=tuple(F(2*k+1,2*N) for k in split)
            R=[(a,tuple(rng.randrange(-5,9) for _ in range(N)))
               for a in ((1,0),(0,1),(1,1),(2,-3),(0,0))]
            for h in (lambda z:z,lambda z:z*z,lambda z:z**3,lambda z:max(z-1,0)):
                y,v,J,c=t.round_halfgrid(shape,W,R,N,h,keep=4)
                assert v<=c and all((N*w).denominator==1 for x,w in y) and len(y)<=5
                if N<=4 or shape==Q:
                    assert len(y)<=4
                if shape==Q:
                    assert set(x for x,w in y)<=set(Q)
                m+=1
    try:
        t.half_pairs(((0,0,0),(1,0,0),(0,1,0),(0,0,1)))
    except ValueError:
        pass
    else:
        raise AssertionError("a rank-three tetrahedron is outside the theorem")
    print("PASS",n,"exact projected conditional-order checks;",m,
          "grid rounds across four convex costs; explicit cevians, diagonals and rank-three countercontrol")


if __name__=="__main__":
    main()
