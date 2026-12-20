"""#732/A255 author replay."""
from fractions import Fraction as F
from pathlib import Path
import sys,random
if "worst_transport_target" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-worst-transport-target.py")
    spec=util.spec_from_file_location("worst_transport_target",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from worst_transport_target import worst_target,segment_target,_cost,net_upper
count=0
A=[((1,0),F(1,2)),((-1,0),F(1,2))]
B=[((0,1),F(1,2)),((0,-1),F(1,2))]
Y=[(-1,0),(1,0),(0,1)]
r=worst_target(A,B,Y);t=segment_target(A,B,(0,0),(0,1))
assert r["contrast"]==0 and t["contrast"]==1
assert t["target"]==(((F(0),F(0)),F(1,2)),((F(0),F(1)),F(1,2)))
count+=1
for p in (2,4,6):
    for Y in ([(1,0),(-1,0),(0,1)],[(1,0),(-1,0),(0,1),(0,-1)]):
        n=len(Y);z=worst_target([((0,0),1)],[(y,F(1,n)) for y in Y],Y,p)
        assert z["contrast"]==1 and len(z["target"])==n
        count+=1
rng=random.Random(732)
for j in range(12):
    def C(n):
        rows=[((rng.randrange(-4,5),rng.randrange(-4,5)),rng.randrange(1,7)) for _ in range(n)]
        M=sum(w for x,w in rows)
        return [(x,F(w,M)) for x,w in rows]
    A,B=C(3),C(4)
    if j%2:
        Y=[(-2,0),(0,1),(2,2)]
    else:
        Y=[(0,0),(0,1),(0,3)]
    z=worst_target(A,B,Y)
    q=segment_target(A,B,Y[0],Y[-1])
    assert z["contrast"]==q["contrast"]
    count+=1
# Discrete p=4 witness certificate with duplicate input coordinates merged.
A=[((0,),F(1,4)),((2,),F(3,4))]
B=[((1,),F(1,4)),((1,),F(1,4)),((3,),F(1,2))]
z=worst_target(A,B,[(0,),(1,),(2,),(3,)],4)
assert z["maps"]==16 and z["contrast"]==_cost(A,z["target"],4)-_cost(B,z["target"],4)
assert net_upper(F(2),2,F(3),F(1,100))==F(5301,2500)
count+=1
print("OK:",count,"sharp witness size, segment endpoints, convexification gap and exact plans")
