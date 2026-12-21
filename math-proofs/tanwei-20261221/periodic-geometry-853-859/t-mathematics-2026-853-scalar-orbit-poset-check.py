"""Cold replay for #853. Only A376 in the same directory is required."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from random import Random
from runpy import run_path

a=run_path(str(Path(__file__).with_name("t-tool-2026-scalar-orbit-poset.py")))
rng=Random(853)

def unrolled(rows,v,r,copies):
    # Independent reference: list actual centers in a longer cell,
    # and test interval incompatibility over five translates in both directions.
    p=len(rows); m=copies*p
    e=[(i,i*v+x,w) for i in range(m) for x,w in rows[i%p]]
    n=len(e); conf=[0]*n
    for j,(i,x,_) in enumerate(e):
        for l,(t,y,_) in enumerate(e):
            if j==l:
                continue
            if any(abs(x-y-m*k*v)>r*(2+abs(i-t-m*k)) for k in range(-2,3)):
                conf[j]|=1<<l
    @lru_cache(None)
    def mx(code):
        if not code:
            return 0
        low=code&(-code); j=low.bit_length()-1; off=code^low
        return max(mx(off),e[j][2]+mx(off&~conf[j]))
    return (sum(w for _,_,w in e)-mx((1<<n)-1))/F(m)

cases=0
for q in range(96):
    p=1+q%3
    rows=tuple(tuple((rng.randrange(-5,6),rng.randrange(0,5))
                     for j in range(rng.randrange(3))) for _ in range(p))
    v=F(rng.randrange(-4,5),3)
    r=abs(v)+F(rng.randrange(0,13),4)
    out=a["periodic_release"](v,rows,r)
    assert out["mean"]==unrolled(rows,v,r,1)==unrolled(rows,v,r,2)
    assert a["verify_cut"]([w for _,_,w in out["labels"]],out["arrow"],out["cert"])
    z=out["offset"]
    assert all(abs(v+z[(i+1)%p]-z[i])<=r for i in range(p))
    cases+=1

rows=(((2,2),(-1,3)),((1,2),(-7,1)),((-8,3),(5,3)),((-7,3),(4,2)))
want=((F(1),F(3)),(F(8,5),F(5,2)),(F(2),F(7,4)),(F(10,3),F(3,2)),
      (F(4),F(5,4)),(F(11,2),F(3,4)),(F(13,2),F(0)))
assert a["staircase"](1,rows)==want
for i,(r,f) in enumerate(want):
    assert unrolled(rows,1,r,2)==f
    if i+1<len(want):
        assert unrolled(rows,1,(r+want[i+1][0])/2,2)==f

# Fixed endpoint phenomenon exactly at drift.
e=[(i,i+2,i+4,1) for i in range(1,40)]+[(0,0,0,0),(40,40,40,0)]
ans=a["finite_intervals"](e,lambda x,y:abs(x-y),1,required=(39,40))
assert ans["score"]==0 and a["staircase"](1,(((3,1),),))==((F(1),F(0)),)

# Finite arbitrary interval metric formulation, against exhaustive subsets.
for q in range(100):
    n=1+q%9
    e=[]
    for i in range(n):
        x=(rng.randrange(5),rng.randrange(5)); z=rng.randrange(-8,9)
        e.append((x,z,z+rng.randrange(4),rng.randrange(6)))
    req={i for i in range(n) if rng.randrange(8)==0}
    k=F(rng.randrange(6),2)
    def d(x,y): return abs(x[0]-y[0])+abs(x[1]-y[1])
    scores=[]
    for mask in range(1<<n):
        j={i for i in range(n) if (mask>>i)&1}
        if req<=j and all(e[i][1]-e[t][2]<=k*d(e[i][0],e[t][0]) for i in j for t in j):
            scores.append(sum(e[i][3] for i in j))
    out=a["finite_intervals"](e,d,k,req)
    assert (None if out is None else out["score"])==(max(scores) if scores else None)
    if out is not None:
        val=out["value"]
        assert all(abs(val[x]-val[y])<=k*d(x,y) for x in val for y in val)

# Euclidean d=2: pair distances <=2, true three-way intersection empty:
# first two unit disks meet only at (0,0); third is centered at (0,3/2).
p=((-1,0),(1,0),(0,F(3,2)))
assert all(sum((x-y)**2 for x,y in zip(b,c))<=4 for b in p for c in p)
assert p[2][1]**2>1
print(f"PASS: {cases} periods verified at 1x and 2x, seven full staircase plateaus,"
      " 100 finite interval oracle cases, drift and true planar countercontrols.")
