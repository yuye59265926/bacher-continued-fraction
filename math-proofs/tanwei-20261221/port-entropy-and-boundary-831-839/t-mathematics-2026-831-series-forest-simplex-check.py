"""Cold author replay of #831; A354 and A353 beside this file."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
from itertools import permutations
import runpy
here=Path(__file__)
A=runpy.run_path(str(here.with_name("t-tool-2026-series-forest-simplex.py")))
B=runpy.run_path(str(here.with_name("t-tool-2026-parallel-port-fits.py")))
series,forest,curvature=(A[x] for x in ("series","forest_pair","curvature"))
ER=B["network_er"]; rng=Random(831354)

def check(s):
    n=s["n"]; edge=s["edges"]; s0,t0,g=s["external"]
    base=[(i,j,w) for i,j,l,w in edge]
    obs=ER(n,base+[(s0,t0,g)],[(i,j) for i,j,l,w in edge])
    for (i,j,l,w),e in zip(edge,obs):
        assert (e==l if w>0 else e<=l)
    assert s0==0
    f=lambda x: t0 if x==1 else (1 if x==t0 else x)
    a,b=forest(n,[(f(i),f(j),w) for i,j,w in base])
    assert (a,b)==(s["tree"],s["forest"])
    assert a+g*b==s["loaded_tree"]
    assert ER(n,base+[(s0,t0,g)],[(s0,t0)])[0]==b/(a+g*b)

# Loaded series of two non-path (Wheatstone) children.
p0=B["diamond"](F(73,120),F(3,5),F(5,6))
p1=B["diamond"](F(7,6),F(4,3),F(4,3))
out=series((p0,p1),F(1,3))
assert out["strict"] and out["u"]==(F(1,2),F(1,6),F(1,3)); check(out)

# One cut is a simplex vertex, not a failed or ambiguous KKT solution.
leaf=(2,((0,1,F(5),F(0)),),F(1,4))
path=(3,((0,2,1,1),(2,1,1,1)),F(0))
out=series((leaf,path),F(1,2))
assert not out["strict"] and out["u"]==(0,1,0); check(out)

# Random allowed series, including genuine terminal edges, independent
# exact full-network Laplacian data and forest partition comparison.
count=0
for rep in range(26):
    q=rng.randrange(2,5)
    g=F(0) if rep%4==0 else F(rng.randrange(1,10),rng.randrange(1,9))
    W=[]; network=[]; offset=q+1
    for j in range(q):
        n=rng.randrange(2,6)
        allowed=[(i,i+1) for i in range(n-1)]
        allowed+=[(i,l) for i in range(n) for l in range(i+2,n) if rng.randrange(3)==0]
        edges=[(i,l,F(rng.randrange(1,12),rng.randrange(1,7))) for i,l in allowed]
        f=lambda i:j+i if i<2 else offset+i-2
        pairs=[(f(i),f(k)) for i,k,_ in edges]
        network.extend((i,k,w) for (i,k),(_,_,w) in zip(pairs,edges))
        W.append((n,edges,pairs,ER(n,edges,[(0,1)])[0]))
        offset+=n-2
    children=[]
    for j,(n,edges,pairs,S) in enumerate(W):
        ge=1/(1/g+sum(x[3] for i,x in enumerate(W) if i!=j)) if g else F(0)
        er=ER(offset,network+[(0,q,g)],pairs)
        e=tuple((u,v,l,w) for (u,v,w),l in zip(edges,er))
        children.append((n,e,ge))
    out=series(children,g)
    assert out["strict"]
    if g:
        D=1/g+sum(x[3] for x in W)
        assert out["u"]==(1/(g*D),)+tuple(x[3]/D for x in W)
    else:
        assert out["u"]==(1,)+(0,)*q
    check(out); count+=q

nc=0
for n in range(2,9):
    for rep in range(30):
        w=[rng.randrange(1,100) for _ in range(n)]
        if rep%2==0: w[0]+=500
        u=tuple(F(x,sum(w)) for x in w)
        v=[F(rng.randrange(-10,11),7) for _ in range(n-1)]
        v.append(-sum(v))
        c=curvature(u,v)
        assert c<=0 and (n>=3 or c==0)
        if n>=3 and any(v): assert c<0
        nc+=1
# Feasible local KKT is not enough if virtual bypasses do not match series.
try: series((p0,p1),F(1,4))
except ValueError: pass
else: raise AssertionError("accepted incorrect external series load")
try: series((leaf,leaf),F(1,2))
except ValueError: pass
else: raise AssertionError("accepted two disconnected blocks")
print("PASS two non-path children and one vertex-phase control;",26,
      "exact loaded series networks;",count,"random children;",nc,
      "simplex curvature checks; invalid bypasses rejected.")
