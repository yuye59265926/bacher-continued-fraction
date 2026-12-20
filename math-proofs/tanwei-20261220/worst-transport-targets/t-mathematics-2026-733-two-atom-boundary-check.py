"""#733/A256 author replay."""
from pathlib import Path
from fractions import Fraction as F
import sys,random
if "two_atom_boundary" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-two-atom-boundary.py")
    spec=util.spec_from_file_location("two_atom_boundary",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from two_atom_boundary import two_atom_segments,transport,_square
count=0
# The set has all centered-two-atom guarantees, but fails without centering.
S=[((1,-1),(1,1)),((-1,1),(1,1)),((-1,-1),(-1,-1))]
A=[((1,-2),F(1,2)),((-1,2),F(1,2))]
B=[((-1,0),F(1,2)),((1,1),F(1,2))]
r=two_atom_segments(A,B,S)
assert r["contrast"]==F(11,2)
S0=S+[((-1,-1),(-1,1)),((-1,-1),(1,-1))]
r=two_atom_segments(A,B,S0)
assert r["contrast"]==F(13,2)
assert r["beta_witness"]==(((-1,0),(-1,0),F(1,2)),((1,1),(1,1),F(1,2)))
count+=1
# Earlier triangle: allow its vertices but not its base. Once the base is
# allowed the true sharp witness appears in the relative interior of a segment.
A=[((1,0),F(1,2)),((-1,0),F(1,2))]
B=[((0,1),F(1,2)),((0,-1),F(1,2))]
S=[(a,a) for a in ((-1,0),(1,0),(0,1))]
assert two_atom_segments(A,B,S)["contrast"]==0
q=two_atom_segments(A,B,S+[((-1,0),(1,0))])
assert q["contrast"]==1 and q["beta_witness"][1][1]==(0,0)
count+=1
# Independently enumerate actual transport contrasts on sampled small grids;
# exact arrangement value upper-bounds all, and equals point restrictions.
rng=random.Random(733)
def true(A,B,W):
    rt=lambda C:transport([v for x,v in C],[v for x,v in W],
                          lambda i,j:_square(C[i][0],W[j][0]))["cost"]
    return rt(A)-rt(B)
for n in (2,3,4):
    for trial in range(3):
        A=[((rng.randrange(-3,4),rng.randrange(-3,4)),F(1,n)) for _ in range(n)]
        B=[((0,1),F(1,3)),((2,-1),F(2,3))]
        S=[((0,0),(2,1)),((1,2),(-1,1))]
        q=two_atom_segments(A,B,S)
        Y=[tuple((1-t)*a+t*b for a,b in zip(u,v)) for u,v in S for t in (0,F(1,2),1)]
        P=max(true(A,B,[(u,F(1,3)),(v,F(2,3))]) for u in Y for v in Y)
        assert P<=q["contrast"]
        assert P==two_atom_segments(A,B,[(u,u) for u in Y])["contrast"]
        count+=1
print("OK:",count,"continuous arrangement, interior witnesses, and centered/noncentered counterexamples")
