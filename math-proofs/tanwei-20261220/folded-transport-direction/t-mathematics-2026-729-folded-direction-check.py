"""#729/A252 author replay, exact rational masses and costs."""
from pathlib import Path
from fractions import Fraction as F
import sys,random
if "folded_direction" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-folded-direction.py")
    spec=util.spec_from_file_location("folded_direction",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from folded_direction import transport_planes
nX=((1,0),0);nY=((0,1),0)
S=[((1,1),F(1,2)),((1,-1),F(1,4)),((-1,1),F(1,8)),((-1,-1),F(1,8))]
T=[((1,1),F(1,16)),((1,-1),F(3,16)),((-1,1),F(1,4)),((-1,-1),F(1,2))]
checks=0
for p in (2,4,6,8):
    a=transport_planes(S,T,p,[nX,nY])
    b=transport_planes(S,T,p,[nX,nY],prune=False)
    assert a["cost"]==b["cost"]
    assert all(x["certified"] and x["reverse_mass"]==0 for x in b["planes"])
    checks+=1
# Fold about a non-axis plane with boundary mass and a nonmirror target.
U=[((2,0),F(1,3)),((0,2),F(1,6)),((1,1),F(1,2))]
V=[((2,0),F(1,6)),((0,2),F(1,2)),((1,1),F(1,3))]
z=transport_planes(U,V,2,[((1,-1),0)])
y=transport_planes(U,V,2,[((1,-1),0)],prune=False)
assert z["cost"]==y["cost"] and y["planes"][0]["certified"]
checks+=1
# Source-only dominance and net source-positive excess do not suffice.
U=[((0,1),F(1,4)),((0,-1),F(1,4)),((10,1),F(1,2))]
V=[((0,1),F(1,2)),((10,-1),F(1,2))]
z=transport_planes(U,V,2,[nY])
r=z["planes"][0]
assert z["cost"]==3 and r["source_deficit"]=={} and r["target_deficit"]
assert r["reverse_mass"]==F(1,4) and r["weighted_reverse"]==1 and r["budget"]==2
checks+=1
# Reverse time and reflect -> target-only dominance, same obstruction.
def flip(a):return [((x,-y),w) for (x,y),w in a]
z2=transport_planes(flip(V),flip(U),2,[nY]);r2=z2["planes"][0]
assert z2["cost"]==3 and r2["reverse_mass"]==F(1,4)
assert r2["target_deficit"]=={} and r2["source_deficit"]
checks+=1
rng=random.Random(729)
for j in range(18):
    def draw(n):
        P=[((rng.randrange(-4,5),rng.randrange(-4,5)),rng.randrange(1,5)) for _ in range(n)]
        m=sum(w for x,w in P)
        return [(x,F(w,m)) for x,w in P]
    U,V=draw(3+j%3),draw(4)
    q=transport_planes(U,V,2+j%3*2,[nX,nY,((1,1),1)])
    for r in q["planes"]:assert 0<=2*r["weighted_reverse"]<=r["budget"]
    checks+=1
print("OK:",checks,"two-plane, oblique, one-sided reverse, and stability cases")
