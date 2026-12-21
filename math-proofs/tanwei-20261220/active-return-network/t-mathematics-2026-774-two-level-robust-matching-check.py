"""A297 exact finite code audit and independent physical cubic replay."""
from fractions import Fraction as F
from itertools import product
import importlib.util
from pathlib import Path
import sys


def load():
    if "a297" in sys.modules:
        return sys.modules["a297"]
    path=Path(__file__).with_name("t-tool-2026-two-level-robust-matching.py")
    spec=importlib.util.spec_from_file_location("a297",path)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


a=load()


def physical_cubic(W,d):
    # Independent repeated Laplacian matrix-vector application, not the
    # energy formula or matching polynomial used by the main tool.
    W=dict(W)
    for i,x in enumerate(d):
        W[0,1+2*i]+=x
    x=[F(1)]+[F(0)]*max(v for u,v in W)
    for _ in range(3):
        y=[F(0)]*len(x)
        for (u,v),w in W.items():
            s=w*(x[u]-x[v])
            y[u]+=s
            y[v]-=s
        x=y
    return x[0]


rows=a.design(6,48,774)
M=a.codebook(rows,partial=True)
A=a.audit(M)
P=a.codebook(rows,partial=False)
AP=a.audit(P)
assert (len(M.candidates),len(P.candidates))==(331,120)
assert A.distance>=6 and AP.distance>=A.distance
assert sum(u!=v for u,v in zip(*(a.word(x,rows) for x in A.witness)))==A.distance
# Complete factorial gives the sharp identical-response fraction 3/4.
Fbook=a.codebook(product((1,2),repeat=6))
assert a.audit(Fbook).distance==16

target=((0,3,-1),(1,4,1),(2,5,-1))
Y=a.word(target,rows)
cap=(A.distance-1)//2
noisy=[F(v)+((-1)**i)*F(2,5) for i,v in enumerate(Y)]
for i in range(cap):
    noisy[i]=1000 if i%2 else -1000
decoded=a.decode(M,noisy)
assert decoded.distance==cap and decoded.matchings==(target,)
assert a.decode(M,Y).distance==0 and a.decode(M,Y).matchings==(target,)

for H in (target,((0,2,1),(1,4,-1))):
    hidden=a.weights(6,H)
    ref=a.weights(6,())
    assert max(v for u,v in hidden)==12  # 13 actual physical vertices
    for row,y in zip(rows[:9],a.word(H,rows)):
        got=physical_cubic(hidden,row)
        refgot=physical_cubic(ref,row)
        assert got==a.cubic_energy(hidden,row) and refgot==a.cubic_energy(ref,row)
        assert got-refgot==2*y

print(f"PASS #774/A297: 48 two-level rows, d_partial={A.distance}, d_perfect={AP.distance}; corrected {cap} bad readings; full-factorial d=16.")
