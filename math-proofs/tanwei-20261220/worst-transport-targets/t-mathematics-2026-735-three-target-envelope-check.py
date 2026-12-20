"""#735/A258 exact author replay. The small brute maps do not use the arrangement."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import sys,random
if "three_target_envelope" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-three-target-envelope.py")
    spec=util.spec_from_file_location("three_target_envelope",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from three_target_envelope import three_targets,is_worst_target,transport
def cost(A,t):
    minima=[min(c) for c,w in A]
    return (transport([w for c,w in A],t,lambda i,j:A[i][0][j]-minima[i])["cost"]+
            sum(A[i][1]*v for i,v in enumerate(minima)))
rng=random.Random(735);count=0
for n in (2,3,4):
    for _ in range(4):
        A=[(tuple(rng.randrange(-8,15) for j in range(3)),F(1,3)) for i in range(3)]
        w=[rng.randrange(1,5) for i in range(n)]
        B=[(tuple(rng.randrange(-8,15) for j in range(3)),F(v,sum(w))) for v in w]
        val=None
        for choices in product(range(3),repeat=n):
            nu=tuple(sum((w for (c,w),k in zip(B,choices) if j==k),F(0)) for j in range(3))
            raw=sum((w*c[j] for (c,w),j in zip(B,choices)),F(0))
            z=cost(A,nu)-raw
            val=z if val is None else max(val,z)
        got=three_targets(A,B,True)
        assert got["contrast"]==val
        for i in range(5):
            for j in range(5-i):
                nu=(F(i,4),F(j,4),F(4-i-j,4))
                assert is_worst_target(nu,got["worst_target_faces"])==(cost(A,nu)-cost(B,nu)==val)
        count+=1
A=[((0,1,4),F(1,2)),((4,1,0),F(1,2))];B=[((1,0,1),F(1))]
z=three_targets(A,B,True)
assert z["contrast"]==1 and set(z["worst_target_faces"])=={((1,F(1)),),((2,F(1)),),((4,F(1)),)}
count+=1
z=three_targets([((2,2,1),1)],[((0,0,0),1)],True)
assert is_worst_target((F(1,3),F(2,3),0),z["worst_target_faces"])
assert not is_worst_target((F(1,3),F(1,3),F(1,3)),z["worst_target_faces"])
count+=1
z=three_targets(A,A,True)
assert z["contrast"]==0 and is_worst_target((F(1,11),F(2,11),F(8,11)),z["worst_target_faces"])
count+=1
print("OK:",count,"brute maps, exact face queries, disconnected and tied regimes")
