"""Cold author replay. Place A355, A353, A354 in this directory."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from random import Random
import runpy
p=Path(__file__).parent
A=runpy.run_path(str(p/"t-tool-2026-skeleton-tree-entropy.py"))
B=runpy.run_path(str(p/"t-tool-2026-parallel-port-fits.py"))
C=runpy.run_path(str(p/"t-tool-2026-series-forest-simplex.py"))
cmp=A["compose"]; er=B["network_er"]; forest=C["forest_pair"]; rng=Random(832355)

def enumerated(n,edges):
    m=len(edges)
    Z=F(0); un=[F(0)]*m; tw=[[F(0)]*m for _ in range(m)]
    from math import prod
    for S in combinations(range(m),n-1):
        par=list(range(n))
        def get(i):
            while i!=par[i]: i=par[i]
            return i
        ok=True
        for k in S:
            i,j,_=edges[k]; i=get(i); j=get(j)
            if i==j: ok=False; break
            par[i]=j
        if not ok: continue
        d=prod(edges[k][2] for k in S)
        Z+=d
        for i in S:
            un[i]+=d
            for j in S: tw[i][j]+=d
    assert Z>0
    x=tuple(v/Z for v in un)
    return Z,x,tuple(tuple(y/Z-x[i]*x[j] for j,y in enumerate(row))
                     for i,row in enumerate(tw))

def check(Q,n):
    W=[(i,j,w) for i,j,l,w in Q["edges"]]
    R=er(Q["nodes"],W,[(i,j) for i,j,l,w in Q["edges"]])
    for (i,j,l,w),x in zip(Q["edges"],R):
        assert x==l if w>0 else x<=l
    blocks=Q["blocks"]
    E=[(*d["edge"],d["conditional_conductance"]) for d in blocks]
    Z,x,cov=enumerated(n,E)
    t=Q["tree_statistics"]
    assert t["inclusion"]==x and t["covariance"]==cov
    from math import prod
    assert forest(Q["nodes"],W)[0]==Z*prod(d["forest"] for d in blocks)
    D=t["diagonal_slack"]
    assert all(D[i][j]==(x[i] if i==j else 0)-cov[i][j]
               for i in range(len(x)) for j in range(len(x)))
    for _ in range(5):
        q=[F(rng.randrange(-4,5)) for i in x]
        assert sum(a*b*D[i][j] for i,a in enumerate(q) for j,b in enumerate(q))>=0

# A non-SP K4 skeleton. One block opens despite every cycle passing locally.
open_net=[]
for i,j in combinations(range(4),2):
    if (i,j)==(0,1):
        E=((0,2,F(1,2),2),(2,1,2,0)); g=F(1)
    elif (i,j)==(2,3):
        E=((0,2,F(3,8),2),(2,1,F(3,8),2)); g=F(1)
    else:
        E=((0,2,F(13,32),2),(2,1,F(13,32),2)); g=F(3,5)
    open_net.append((i,j,3,E,g))
B=cmp(4,open_net); assert not B["strict"]; check(B,4)
assert B["tree_statistics"]["inclusion"]==(0,F(5,8),F(5,8),F(5,8),F(5,8),F(1,2))
full=[(i,j,3,((0,2,F(3,8),2),(2,1,F(3,8),2)),1) for i,j in combinations(range(4),2)]
B=cmp(4,full); assert B["strict"]; check(B,4)
assert B["tree_statistics"]["inclusion"]==(F(1,2),)*6
try: cmp(4,open_net[:-1]+[(*open_net[-1][:-1],F(9,10))])
except ValueError: pass
else: raise AssertionError("wrong load accepted")

networks=0; blocks=0
for rep in range(24):
    n=3+rep%4
    skeleton=[(i,i+1) for i in range(n-1)]
    skeleton.extend((i,j) for i in range(n) for j in range(i+2,n) if rng.randrange(2)==0)
    groups=[]; actual=[]; off=n
    for s,t in skeleton:
        k=rng.randrange(2,5)
        # local path connects terminal 0 to 1; some blocks have actual direct edge.
        path=[0]+list(range(2,k))+[1]
        E=[(i,j) for i,j in zip(path,path[1:])]
        E.extend((i,j) for i,j in combinations(range(k),2)
                 if (i,j) not in E and (j,i) not in E and rng.randrange(3)==0)
        W=[(i,j,F(rng.randrange(1,7),rng.randrange(1,6))) for i,j in E]
        f=lambda i:s if i==0 else (t if i==1 else off+i-2)
        ports=[(f(i),f(j)) for i,j,w in W]
        actual.extend((i,j,w) for (i,j),(_,_,w) in zip(ports,W))
        groups.append((s,t,k,W,ports))
        off+=k-2
    R=er(off,actual,skeleton); params=[]
    for (s,t,k,W,ports),T in zip(groups,R):
        obs=er(off,actual,ports)
        A0,B0=forest(k,W); g=1/T-A0/B0
        params.append((s,t,k,tuple((i,j,l,w) for (i,j,w),l in zip(W,obs)),g))
    cert=cmp(n,params)
    assert cert["strict"]
    check(cert,n); networks+=1; blocks+=len(params)
print("PASS",networks,"random skeleton graphs;",blocks,"true blocks;",
      "K4 positive and forced-open cases, exact tree enumeration, covariance and assembled determinants.")
