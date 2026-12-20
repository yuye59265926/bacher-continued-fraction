"""#731/A254 exact author replay."""
from fractions import Fraction as F
from pathlib import Path
import sys,random
if "folded_cost_profile" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-folded-cost-profile.py")
    spec=util.spec_from_file_location("folded_cost_profile",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from folded_cost_profile import profile_planes,sharp_increment,projective
ax=((0,1),0);count=0
# Same projection, different perpendicular radius: quadratic quotient cannot
# be reused for the fourth power.
S=[((0,1),F(3,5)),((7,-1),F(2,5))]
T=[((0,1),F(1,5)),((0,-1),F(1,5)),((0,-5),F(3,5))]
q2=profile_planes(S,T,2,[ax],"osc")
q4=profile_planes(S,T,4,[ax],"sharp")
assert q2["planes"][0]["certified"] and q2["planes"][0]["reverse_mass"]==0
assert not q4["planes"][0]["certified"] and q4["planes"][0]["reverse_mass"]==F(1,5)
assert q4["cost"]==F(9098,5)
count+=1
# Genuine general-p equal-profile case: different signs of perpendicular
# component, same radius and projection.
S=[((3,1),F(3,5)),((-3,-1),F(2,5))]
T=[((0,1),F(1,4)),((0,-1),F(3,4))]
q=profile_planes(S,T,4,[ax],"osc")
assert q["planes"][0]["certified"] and q["cost"]==F(559,5)
count+=1
# Finite target only: different projection and orthogonal radius, but the
# costs to its two support points differ by exactly the same additive gauge.
S=[((4,1),F(3,5)),((2,-2),F(2,5))]
q=profile_planes(S,T,4,[ax],"osc")
assert q["planes"][0]["certified"]
assert projective((256,400),(25,169))==0
count+=1
# Directed metric can be exactly zero even when symmetric projective metric
# is strictly positive; pruning then keeps the exact cost.
S=[((4,1),F(3,5)),((0,-1),F(2,5))]
a=profile_planes(S,T,4,[ax],"osc")
b=profile_planes(S,T,4,[ax],"sharp")
assert a["planes"][0]["profile_budget"]>0
assert b["planes"][0]["certified"] and b["cost"]==a["cost"]==204
count+=1
assert sharp_increment((0,16),(16,0),(256,400),(400,256))==0
assert sharp_increment((256,400),(400,256),(0,16),(16,0))==128
count+=1
rng=random.Random(731)
for j in range(12):
    A=tuple(tuple(rng.randrange(20) for _ in range(4)) for i in range(3))
    B=tuple((a[1],a[0],a[3],a[2]) for a in A) # one reflection permutation
    def d(i,j):return sharp_increment(A[i],B[i],A[j],B[j])
    assert d(0,2)<=d(0,1)+d(1,2) and 0<=d(0,2)<=projective(A[0],A[2])
    count+=1
for j in range(8):
    def cloud(n):
        C=[((rng.randrange(-4,5),rng.randrange(-4,5)),rng.randrange(1,6)) for _ in range(n)]
        m=sum(w for x,w in C)
        return [(x,F(w,m)) for x,w in C]
    U,V=cloud(3),cloud(4)
    H=[ax,((1,0),0)]
    a=profile_planes(U,V,4,H,"osc",False)
    b=profile_planes(U,V,4,H,"sharp")
    assert a["cost"]==b["cost"]
    assert all(y["profile_budget"]<=x["profile_budget"] 
               for x,y in zip(a["planes"],b["planes"]))
    count+=1
print("OK:",count,"nonquadratic reverse, exact quotient, directed improvement and multi-plane checks")
