"""A354 | exact certificate for series composition of inverse-ER blocks.

Each child is (n, edges, local_virtual_conductance). Its terminals are 0,1.
A genuine edge: (u,v,target_effective_resistance,candidate_conductance).
An original terminal edge is allowed. series(children,g) validates exact
local and series KKT and returns weights, partition masses and their support.
General convex simplex optimization is a theorem, not implemented here.
Requires t-tool-2026-parallel-port-fits.py (A353) beside this file.
"""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import runpy


def det(A):
    B=[list(x) for x in A]
    out=F(1)
    for j in range(len(B)):
        i=next((i for i in range(j,len(B)) if B[i][j]),None)
        if i is None: return F(0)
        if i!=j: B[i],B[j]=B[j],B[i]; out=-out
        d=B[j][j]; out*=d
        for i in range(j+1,len(B)):
            x=B[i][j]/d
            for k in range(j+1,len(B)):
                B[i][k]-=x*B[j][k]
            B[i][j]=F(0)
    return out


def forest_pair(n,edges):
    """Spanning tree and two rooted forest weights, terminals 0 and 1."""
    L=[[F(0) for _ in range(n)] for _ in range(n)]
    for i,j,w in edges:
        w=F(w)
        if not(0<=i<n and 0<=j<n and i!=j) or w<0:
            raise ValueError("invalid weighted edge")
        L[i][i]+=w; L[j][j]+=w; L[i][j]-=w; L[j][i]-=w
    return det([x[1:] for x in L[1:]]),det([x[2:] for x in L[2:]])


def curvature(u,v):
    """Hessian quadratic form of the simplex entropy correction; interior only."""
    u=tuple(map(F,u)); v=tuple(map(F,v))
    if len(u)<2 or len(u)!=len(v) or min(u)<=0 or sum(u)!=1 or sum(v)!=0:
        raise ValueError("interior simplex and tangent vector required")
    return sum(a*a*(1/(1-b)-1/b) for a,b in zip(v,u))


def series(children,g):
    g=F(g)
    if g<0 or len(children)<2: raise ValueError("invalid external load or children")
    ER=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-parallel-port-fits.py")))["network_er"]
    data=[]
    for n,edges,e in children:
        e=F(e)
        if type(n) is not int or n<2 or e<0: raise ValueError("invalid block")
        E=tuple((i,j,F(l),F(w)) for i,j,l,w in edges)
        seen=set(); links=[set() for _ in range(n)]
        for i,j,l,w in E:
            k=tuple(sorted((i,j)))
            if (type(i) is not int or type(j) is not int or
                    not(0<=i<n and 0<=j<n and i!=j) or k in seen or l<=0 or w<0):
                raise ValueError("requires a simple child with positive targets")
            seen.add(k); links[i].add(j); links[j].add(i)
        todo=[0]; connected={0}
        while todo:
            J=links[todo.pop()]-connected
            connected.update(J); todo.extend(J)
        if len(connected)!=n: raise ValueError("disconnected permitted child topology")
        actual=[(i,j,w) for i,j,l,w in E]
        A,B=forest_pair(n,actual)
        assert A>=0 and B>=0
        if A+e*B<=0: raise ValueError("loaded child disconnected")
        R=ER(n,actual+[(0,1,e)],[(i,j) for i,j,l,w in E]+[(0,1)])
        for (i,j,l,w),f in zip(E,R):
            if (w>0 and f!=l) or (w==0 and f>l):
                raise ValueError(("local KKT mismatch",i,j,l,w,f))
        assert R[-1]==B/(A+e*B)
        data.append((n,E,e,A,B,R[-1]))
    q=len(data)
    opened=[i for i,d in enumerate(data) if d[3]==0]
    if g==0:
        if opened or any(d[2] for d in data): raise ValueError("bad unloaded series")
    else:
        if len(opened)>1: raise ValueError("two gaps cannot be bypassed by one edge")
        for i,d in enumerate(data):
            other=[x for j,x in enumerate(data) if j!=i]
            want=F(0) if any(x[3]==0 for x in other) else 1/(1/g+sum(x[4]/x[3] for x in other))
            if d[2]!=want: raise ValueError(("wrong bypass conductance",i,d[2],want))
    K=(prod(d[3] for d in data),)+tuple(
        g*y[4]*prod(x[3] for j,x in enumerate(data) if j!=i) for i,y in enumerate(data))
    Z=sum(K)
    assert Z>0
    u=tuple(x/Z for x in K)
    assert u[1:]==tuple(d[2]*d[5] for d in data)
    n=q+1
    edges=[]
    for j,(m,E,*_) in enumerate(data):
        f=lambda i:j+i if i<2 else n+i-2
        edges.extend((f(i),f(k),l,w) for i,k,l,w in E)
        n+=m-2
    return {"u":u,"tree":K[0],"forest":sum(y[4]*prod(x[3] for j,x in enumerate(data) if j!=i)
                 for i,y in enumerate(data)),"loaded_tree":Z,"n":n,
            "edges":tuple(edges),"external":(0,q,g),
            "strict":all(w>0 for i,j,l,w in edges)}
