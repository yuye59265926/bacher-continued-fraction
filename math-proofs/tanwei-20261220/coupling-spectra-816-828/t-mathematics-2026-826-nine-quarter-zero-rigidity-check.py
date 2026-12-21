"""Cold author replay; place A348 and A349 beside this script."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import runpy
here=Path(__file__)
A=runpy.run_path(str(here.with_name("t-tool-2026-nine-quarter-zero-rigidity.py")))
U=runpy.run_path(str(here.with_name("t-tool-2026-uniform-zero-menu.py")))
diagnose,construct=(A[x] for x in ("diagnose","construct"))
rng=Random(826349)

# All small dimension support masks; exact extremal split count by permutations.
stats={}
for bits in range(1<<16):
    z=bits.bit_count()
    if z<9: continue
    mask=[{j for j in range(4) if bits>>(4*i+j)&1} for i in range(4)]
    c=diagnose(mask); k=c["kind"]; stats[k]=stats.get(k,0)+1
    if z==9: assert k in ("excluded","split")
    else: assert k=="excluded"
assert stats["split"]==4*4*6

def groups(k,match):
    # First k rows and columns high. Low rows i, low cols match[i] carry
    # the additional matching; projection proof never needs numerical solvers.
    x=[set() for _ in range(4*k)]
    for i in range(k):
        x[i].update(range(k+3*i,k+3*i+3))
    for i,j in enumerate(match):
        x[k+i].update((i//3,k+j))
    return x

def permute(x):
    n=len(x); P=list(range(n)); Q=P.copy(); rng.shuffle(P); rng.shuffle(Q)
    return [{Q[j] for j in x[i]} for i in P]

cycles=0
for k in range(2,34):
    match=[3*i+j if j!=2 else 3*((i+1)%k)+2 for i in range(k) for j in range(3)]
    for x in (groups(k,match),permute(groups(k,match))):
        c=diagnose(x)
        assert c["reason"]=="split-cycle" and c["blocked_norm_squared"]==A["SHAPE_SQUARED"]
        cycles+=1
x=groups(3,[3*((i+j)%3)+j for i in range(3) for j in range(3)])
assert diagnose(x)["reason"].startswith("three-way")
for n in range(1,20):
    x=permute(groups(n,list(range(3*n))))
    d=diagnose(x); assert d["kind"]=="split" and len(d["blocks"])==n
    for R,C in d["blocks"]:
        expected=[{1,2,3},{0,1},{0,2},{0,3}]
        for i,g in enumerate(R):
            assert x[g]=={C[j] for j in expected[i]}
# Paired case with forced deficit, and an independently realizable true pair.
x=[{0,1,2},{0,3},{0,4},set(),set()]
assert diagnose(x)["reason"]=="paired-row-deficit"
H=[[-1,-1,-1],[-1,F(1,2),F(1,2)],[-1,F(1,2),F(1,2)]]
assert U["certify_norm"](H,F(1733,1000))
assert diagnose([{j for j,x in enumerate(y) if x==-1} for y in H])["kind"]=="unresolved"
assert (3+F(1,324))*2*36**2 < 25*324  # B<5/36 via exact squared comparison
assert 2+F(29,36)**2+F(31,36)**2/2>A["DENSITY_SQUARED"]
T=F(1733,1000); B=F(1,400)
assert T*T>A["SHAPE_SQUARED"] and B*B>2*A["SHAPE_SQUARED"]/10**6
assert F(27,4)*(1-B)**2>2*T*T
assert F(15,2)-3*T-F(15,2)*B>F(13,10)*T
assert (9-4*T-9*B)*F(86,100)>T

tables=0
for m in (32,33,34,35,36,39,40,43,48,52,57,64,73):
    b=(-m)%4; a=(m-3*b)//4; mx=9*a+6*b
    for z in (0,2*m,2*m+1,mx):
        out=construct(m,z); f=out["entry"]
        M=[[f(i,j) for j in range(m)] for i in range(m)]
        assert all(sum(row)==1 for row in M)
        assert all(sum(col)==1 for col in zip(*M))
        assert all(x>=0 for row in M for x in row)
        assert sum(x==0 for row in M for x in row)==z==out["zero_count"]
        tables+=1
print("PASS",sum(stats.values()),"4x4 high-density masks;",stats["split"],
      "extremal split masks;",cycles,"split-cycle controls;",
      tables,"exact budget couplings; paired, three-way and rational band checks.")
