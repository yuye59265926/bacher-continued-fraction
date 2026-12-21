"""Cold author replay. Place A356 and A353 beside this file."""
from fractions import Fraction as F
from random import Random
from pathlib import Path
import runpy
here=Path(__file__)
A=runpy.run_path(str(here.with_name("t-tool-2026-multiport-maxdet.py")))
B=runpy.run_path(str(here.with_name("t-tool-2026-parallel-port-fits.py")))
cert,ext,rec=(A[k] for k in ("certificate","strict_extension","recession"))
er=B["network_er"]; rng=Random(833356)
targets=[(i,3,1) for i in range(3)]

def X(d): return [[F(d),F(d)/2],[F(d)/2,F(d)]]
for d in (F(1,2),F(3,2),F(2999,1000),3,F(7,2),4):
    f=ext(3,4,targets,X(d),[(F(1,3),F(1,3))])
    assert f["slack"]==(1-F(d)/3,)*3 and f["certified_finite"]==(d<3)
    r=rec(3,4,targets,X(d),[1,1,1])
    assert r["slope"]==d-3 and r["certified_infinite"]==(d>=3)
assert rec(3,5,targets+[(3,4,1)],X(3),[1,1,1,0])["certified_infinite"]
assert rec(3,4,[(0,1,1)]+targets,X(2),[1,0,0,0])["slope"]==1

q=cert(3,[(4,[(i,j,l,F(2,3)) for i,j,l in targets])]*2)
assert q["strict"] and q["covariance"]==tuple(map(tuple,X(F(3,2))))
assert all(C==((F(1,2),),) for C,S in q["parts"])

def verify(b,blocks):
    n=b; W=[]; options=[]
    for m,E in blocks:
        f=lambda i:i if i<b else n+i-b
        Q=[(f(i),f(j)) for i,j,w in E]
        W.extend((i,j,w) for (i,j),(_,_,w) in zip(Q,E))
        options.append(Q); n+=m-b
    fitted=[]
    for (m,E),P in zip(blocks,options):
        R=er(n,W,P)
        fitted.append((m,[(i,j,r+(0 if w else F(1,10)),w) for (i,j,w),r in zip(E,R)]))
    S=cert(b,fitted)
    W0=[(i,j,w) for i,j,l,w in S["edges"]]
    assert W0==W
    assert S["predictions"]==er(n,W,[(i,j) for i,j,w in W])
    cov=S["covariance"]
    R0=er(n,W,[(0,i) for i in range(1,b)])
    assert tuple(cov[i][i] for i in range(b-1))==R0
    return S

# Actual interior zero despite full rank boundary and connected true graph.
q=verify(3,[(3,[(0,1,1),(1,2,1),(0,2,1)]),(4,[(0,3,1),(1,3,1),(2,3,0)])])
assert not q["strict"]
cases=0; edges=0
for _ in range(32):
    b=rng.randrange(3,7); groups=[]
    for _ in range(rng.randrange(2,5)):
        n=b+rng.randrange(1,4)
        E=[(i,b,F(rng.randrange(1,8),rng.randrange(1,4))) for i in range(b)]
        E+=[(b,j,F(rng.randrange(1,8),rng.randrange(1,4))) for j in range(b+1,n)]
        if n>b+1: E.append((0,b+1,F(rng.randrange(0,5))))
        groups.append((n,E)); edges+=len(E)
    verify(b,groups); cases+=1
print("PASS",cases,"rational multiport networks;",edges,
      "physical edges; three-port strict/equality/fail domain, K3,2, and opened edge controls.")
