"""A355 | rational certificates for two-terminal substitution on a graph.

Skeleton is simple and connected. A block is (skeleton_u,skeleton_v,n,E,g)
where n is local vertex count, local terminals are 0,1, real edge list E
contains (u,v,target_ER,candidate_conductance), and g is the outside
candidate conductance. Blocks can have one real terminal edge. Their
interiors are distinct. compose checks local KKT, skeleton KKT compatibility,
and returns true fit status and the weighted skeleton tree covariance.
It verifies candidates, not a numerical optimizer. Uses A353 and A354 from
the same directory. The stand-alone tree_cov accepts rational c>=0.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import runpy

@lru_cache(maxsize=1)
def _deps():
    d=Path(__file__).parent
    a=runpy.run_path(str(d/"t-tool-2026-parallel-port-fits.py"))
    b=runpy.run_path(str(d/"t-tool-2026-series-forest-simplex.py"))
    return a["inverse"],a["network_er"],b["forest_pair"]


def tree_cov(n,weights):
    """Exact mean, covariance and diagonal-minus-covariance on tree edges."""
    if type(n) is not int or n<2: raise ValueError("requires integer n>=2")
    w=tuple((i,j,F(c)) for i,j,c in weights)
    L=[[F(0) for _ in range(n)] for _ in range(n)]
    for i,j,c in w:
        if not(0<=i<n and 0<=j<n and i!=j) or c<0:
            raise ValueError("invalid weighted edge")
        L[i][i]+=c; L[j][j]+=c; L[i][j]-=c; L[j][i]-=c
    iv,_,_=_deps()
    X=iv([y[:-1] for y in L[:-1]])
    def val(i,j):
        return F(0) if i==n-1 or j==n-1 else X[i][j]
    G=[[val(i,k)-val(i,l)-val(j,k)+val(j,l) for k,l,_ in w] for i,j,_ in w]
    x=tuple(c*G[e][e] for e,(_,_,c) in enumerate(w))
    assert sum(x)==n-1
    adj=tuple(tuple(c*d*G[i][j]**2 for j,(_,_,d) in enumerate(w))
              for i,(_,_,c) in enumerate(w))
    cov=tuple(tuple(x[i]*(i==j)-adj[i][j] for j in range(len(w))) for i in range(len(w)))
    return {"inclusion":x,"covariance":cov,"diagonal_slack":adj,
            "port_resistance":tuple(G[i][i] for i in range(len(w)))}


def _local(n,edges,g):
    if type(n) is not int or n<2 or g<0: raise ValueError("invalid local shape")
    E=tuple((i,j,F(l),F(w)) for i,j,l,w in edges)
    marked=set()
    for i,j,l,w in E:
        a=tuple(sorted((i,j)))
        if (type(i) is not int or type(j) is not int or not(0<=i<n and 0<=j<n and i!=j)
                or a in marked or l<=0 or w<0):
            raise ValueError("invalid simple block")
        marked.add(a)
    _,er,fp=_deps()
    W=[(i,j,w) for i,j,_,w in E]
    A,B=fp(n,W)
    if A+g*B<=0 or B<=0: raise ValueError("loaded child disconnected")
    R=er(n,W+[(0,1,g)],[(i,j) for i,j,_,_ in E]+[(0,1)])
    for (i,j,l,w),rho in zip(E,R):
        if (w>0 and rho!=l) or (w==0 and rho>l):
            raise ValueError(("block KKT mismatch",i,j,l,w,rho))
    c=A/B
    assert R[-1]==1/(c+g)
    return E,c,A,B,R[-1]


def compose(n,blocks):
    if type(n) is not int or n<2: raise ValueError("invalid skeleton shape")
    data=[]; seen=set()
    for s,t,b,edges,g in blocks:
        uv=tuple(sorted((s,t)))
        if type(s) is not int or type(t) is not int or not(0<=s<n and 0<=t<n and s!=t) or uv in seen:
            raise ValueError("requires a simple skeleton")
        seen.add(uv); g=F(g)
        E,c,A,B,T=_local(b,edges,g)
        data.append((s,t,b,E,g,c,A,B,T))
    W=[(s,t,c) for s,t,_,_,_,c,_,_,_ in data]
    tree=tree_cov(n,W)
    edges=[]; fibers=[]; v=n
    for (s,t,b,E,g,c,A,B,T),R,x in zip(data,tree["port_resistance"],tree["inclusion"]):
        if R!=T: raise ValueError(("skeleton port mismatch",s,t,R,T))
        assert x==1-g*T
        mp=lambda i:s if i==0 else (t if i==1 else v+i-2)
        edges.extend((mp(i),mp(j),l,w) for i,j,l,w in E)
        fibers.append({"edge":(s,t),"tree":A,"forest":B,
                       "conditional_conductance":c,"outside":g,"port":T})
        v+=b-2
    return {"nodes":v,"edges":tuple(edges),"strict":all(w>0 for i,j,l,w in edges),
            "tree_statistics":tree,"blocks":tuple(fibers)}
