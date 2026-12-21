"""Cold replay A368: exact dual-port critical direction vs primal QP and full graph."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from random import Random
u=run_path(str(Path(__file__).with_name("t-tool-2026-separator-critical-cone.py")))
E,W,J,st=u["suppressor"]()
P,G,H,idx=u["matrix"](E,W,J)
M=u["boundary_schur"](H,range(5),(5,6))
assert M==[[F(13,33),-F(2,33)],[-F(2,33),F(13,33)]]
k=(0,0,0,0,0,-1,F(1,13))
v,res,lam,dim=u["dual"](E,W,J,k,st)
assert v==(F(-2),F(-2),F(2,13),F(2,13),F(-6,13),F(167,65),F(1,5))
assert res==(0,)*7 and u["primal"](H,k,st)[0]==v
assert u["dual"](E,W,J,(0,0,0,0,0,1,1),st)[0]==(0,)*7

# Compute the physical grid from its actual seven edges without P,G,metric.
edges=((0,3),(3,1),(0,4),(4,2),(1,2),(0,1),(0,2))
def full(weights):
    n=4
    L=u["Z"](n,n); cols=[]
    for w,(a,b) in zip(weights,edges):
        B=[F((a==j)-(b==j)) for j in range(1,n+1)]
        cols.append(B)
        for i,x in enumerate(B):
            for j,y in enumerate(B):
                L[i][j]+=w*x*y
    D=u["mm"](u["mm"](cols,u["inv"](L)),u["tr"](cols))
    return tuple(D[i][i] for i in range(7)),[[x*x for x in r] for r in D]
base=(F(2),F(2),F(2),F(2),F(1,10),F(0),F(0))
targets,H0=full(base)
assert H==H0
for t in (F(1,1000),F(1,10000),F(1,100000)):
    w=tuple(x+t*y for x,y in zip(base,v))
    assert min(w)>0
    L,h=full(w)
    assert L[-1]>targets[-1] and L[-2]<targets[-2]
    assert abs((L[-1]-targets[-1])/t-F(1,13))<25*t
    assert abs((L[-2]-targets[-2])/t+1)<25*t

rng=Random(845368)
cnt=0
for q in (1,2,3,4):
    for s in range(12):
        J=u["I"](q)
        U=[]
        for n in (2,3,1):
            B=[[F(rng.randrange(-2,3)) for j in range(n)] for i in range(n)]
            P=u["add"](u["I"](n),u["mm"](u["tr"](B),B))
            G=[[F(rng.randrange(-4,5),3) for i in range(q)] for _ in range(n)]
            U.append((P,G))
        W=u["I"](q)
        k=tuple(F(rng.randrange(-7,8),5) for _ in range(6+q))
        state="".join(rng.choice("+?-") for _ in k)
        if s%4==0:
            state=state[:6]+"?"*q
        _,_,H,_=u["matrix"](U,W,J)
        v,r=u["primal"](H,k,state)
        w,z,L,dd=u["dual"](U,W,J,k,state)
        assert (w,z)==(v,r) and dd<=2*q
        cnt+=1
print("PASS:",cnt,"exact primal vs separator port QPs; physical negative coupling;",
      "3 exact positive finite rays with increasing weak target")
