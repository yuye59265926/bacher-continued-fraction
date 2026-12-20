"""#730/A253 author checks with exact rational data."""
from pathlib import Path
from fractions import Fraction as F
import sys,random
if "folded_geometric_defect" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-folded-geometric-defect.py")
    spec=util.spec_from_file_location("folded_geometric_defect",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from folded_geometric_defect import quadratic_planes
ax=((0,1),0)
S=[((3,1),F(3,5)),((-7,-1),F(2,5))]
count=0
for e in (F(0),F(1,100),F(1,32),F(1,10),F(1,3)):
    T=[((0,1),F(1,8)),((e,1),F(1,8)),
       ((0,-1),F(3,8)),((e,-1),F(3,8))]
    z=quadratic_planes(S,T,[ax])
    r=z["planes"][0]
    assert r["pointwise_budget"]==F(8,5)
    assert r["geometric_budget"]==min(F(8,5),8*e)
    assert r["certified"]==(e==0)
    assert r["reverse_mass"]<=min(F(1,5),e)
    if e==0:assert z["cost"]==F(132,5)
    count+=1
# Oblique border with an exact reverse-free quotient although supports differ.
# Rotate (x,y)->(x-y,x+y), scaling squared distances by two.
def rotate(Z):return [((x-y,x+y),w) for (x,y),w in Z]
T=[((0,1),F(1,4)),((0,-1),F(3,4))]
z=quadratic_planes(rotate(S),rotate(T),[((-1,1),0)])
assert z["cost"]==F(264,5) and z["planes"][0]["certified"]
count+=1
# Sharp coefficient still comes from the prior two-column physical example.
U=[((0,1),F(1,4)),((0,-1),F(1,4)),((10,1),F(1,2))]
V=[((0,1),F(1,2)),((10,-1),F(1,2))]
z=quadratic_planes(U,V,[ax]);r=z["planes"][0]
assert r["geometric_budget"]==r["pointwise_budget"]==2*r["reverse_weighted"]==2
count+=1
rng=random.Random(730)
for j in range(20):
    def cloud(n):
        C=[((rng.randrange(-4,5),rng.randrange(-4,5)),rng.randrange(1,6)) for _ in range(n)]
        m=sum(w for x,w in C)
        return [(x,F(w,m)) for x,w in C]
    U,V=cloud(3+j%3),cloud(4)
    H=[ax,((1,0),0),((1,1),1)]
    a=quadratic_planes(U,V,H)
    b=quadratic_planes(U,V,H,prune=False)
    assert a["cost"]==b["cost"]
    assert all(2*z["reverse_weighted"]<=z["geometric_budget"]<=z["pointwise_budget"] 
               for z in b["planes"])
    count+=1
print("OK:",count,"quotient, approximate defect, sharp transfer and multiaxis cases")
