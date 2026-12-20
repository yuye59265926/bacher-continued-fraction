"""#724/A247 author replay."""
import sys,random
from pathlib import Path
from fractions import Fraction as F
from itertools import product
if "v_bottleneck_aggregation" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-v-bottleneck-aggregation.py")
    spec=util.spec_from_file_location("v_bottleneck_aggregation",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from v_bottleneck_aggregation import root_bounds,universal_integrals,core_bracket,solve_weights,bottleneck_bracket
count=0
rng=random.Random(724)
for _ in range(50):
    x=F(rng.randrange(0,10000),rng.randrange(1,1000));n=rng.randrange(2,9)
    l,r=root_bounds(x,n,28)
    assert l**n<=x<=r**n and r-l<=F(1,2**28)
    count+=1
for s in (3,4,8):
    T,I=universal_integrals(s,8)
    T2,I2=universal_integrals(s,32)
    assert 0<T[0]<=T2[0]<=T2[1]<=T[1]
    assert 0<I[0]<=I2[0]<=I2[1]<=I[1]
    a=core_bracket(s,s,s,16)
    b=core_bracket(s,s*2**s,s*2**s,16)
    assert b==(a[0]/4,a[1]/4)
    count+=1
# Independently enumerate all active level partitions for s=4. The roots
# take a square, so both profile and energy are rational in these checks.
for n in range(1,6):
    for seed in range(4):
        u=[F(i+1,n+1) for i in range(n)]
        K=[F(rng.randrange(1,20),7) for j in range(n)]
        b=F(rng.randrange(1,18),5)
        X=[b*(k*k-j*j) for j,k in zip([F(0)]+u,u)]
        costs=[]
        for flags in product((0,1),repeat=n-1):
            ends=[0]+[i+1 for i,f in enumerate(flags) if f]+[n]
            r=[min(F(1),sum(X[a:c])/(F(3,2)*sum(K[a:c])))
               for a,c in zip(ends,ends[1:])]
            if r!=sorted(r):continue
            costs.append(b*u[-1]**2+sum(sum(K[a:c])*v**3-sum(X[a:c])*v*v
                       for a,c,v in zip(ends,ends[1:],r)))
        ref=min(costs); q=solve_weights(4,b,u,K)
        assert q["lo"]<=ref<=q["hi"]
        count+=1
r=[F(1,2),F(2,3)]
# K=1,1 after factoring a common coefficient, and b chosen to force Q=1/4.
g=solve_weights(4,F(27,8),r,[1,1])
assert g["blocks"]==((0,2),) and g["profile"]==((F(1,4),F(1,4)),)*2
assert g["lo"]==g["hi"]==F(11,8)
count+=1
for rows in ([(F(1,2),4,4),(F(2,3),4,4)],[(F(1,2),4,6)]):
    q=bottleneck_bracket(4,0,rows)
    assert q["lo"]==q["hi"]==0
    z=bottleneck_bracket(4,1000,rows)
    assert z["lo"]==sum(k[0] for k in z["core_bounds"])
    assert z["hi"]==sum(k[1] for k in z["core_bounds"])
    count+=1
print("OK:",count,"exact kth roots, universal brackets, brute partitions and pooled checks")
