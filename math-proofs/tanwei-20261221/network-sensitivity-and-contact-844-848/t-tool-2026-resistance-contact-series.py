"""A369: exact high-order Taylor contact for graph log-det reverse targets.
Coordinates have no factorials: w=w0+sum t^j v_j. Small QPs via same-dir
A368 separator-critical-cone (which in turn loads A367 response-rank).
"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

A=run_path(str(Path(__file__).with_name("t-tool-2026-separator-critical-cone.py")))
Z,mm,tr,inv,add,mv,primal=(A[k] for k in ("Z","mm","tr","inv","add","mv","primal"))

def transfer(vertices,edges,w):
    """Ground vertex 0; returns transfer-current volt matrix for all allowed edges."""
    edges=tuple(edges);n=vertices-1
    V=tuple(map(F,w))
    if len(V)!=len(edges) or min(V)<0 or len({tuple(sorted(x)) for x in edges})!=len(edges):
        raise ValueError("need nonnegative weights and simple edges")
    L=Z(n,n)
    B=[]
    for (i,j),u in zip(edges,V):
        if i==j or min(i,j)<0 or max(i,j)>=vertices:
            raise ValueError("invalid edge")
        x=[F((i==k)-(j==k)) for k in range(1,vertices)]
        B.append(x)
        for k,a in enumerate(x):
            for l,b in enumerate(x):
                L[k][l]+=u*a*b
    return mm(mm(B,inv(L)),tr(B))

def square_H(T):
    return [[z*z for z in r] for r in T]

def contact(T,w0,coeffs,order,base_targets=None,cap=16):
    """coeffs starts at t^1 target coefficient. Missing higher terms treated as 0.
    Return (v_k, residual_k, updated states) at each order. Unknown contacts are '?'.
    """
    T=[list(map(F,row)) for row in T]
    H=square_H(T);n=len(H)
    L0=tuple(T[i][i] for i in range(n))
    if base_targets is None:
        base_targets=L0
    ell=tuple(map(F,base_targets));w=tuple(map(F,w0))
    c=tuple(tuple(map(F,row)) for row in coeffs)
    if len(w)!=n or len(ell)!=n or any(len(q)!=n for q in c) or order<0:
        raise ValueError("invalid sizes")
    if any(x<0 or e<z or (x and e!=z) for x,e,z in zip(w,ell,L0)):
        raise ValueError("not a base optimum")
    state="".join("+" if w[i]>0 else "-" if ell[i]>L0[i] else "?" for i in range(n))
    vals=[];history=[T];weights=[]
    def mult(v,U):
        return mm(T,[[a*b for b in row] for a,row in zip(v,U)])
    for k in range(1,order+1):
        V=Z(n,n)
        for j in range(1,k):
            V=add(V,mult(weights[j-1],history[k-j]),-1)
        target=c[k-1] if k<=len(c) else (F(0),)*n
        f=tuple(x-V[i][i] for i,x in enumerate(target))
        v,g=primal(H,f,state,cap)
        weights.append(v)
        history.append(add(V,mult(v,T),-1))
        state="".join("+" if s=="?" and x>0 else "-" if s=="?" and y>0 else s
                      for s,x,y in zip(state,v,g))
        vals.append((v,g,state))
    return tuple(vals)

def order_bound(ground_dimension,edge_count,target_degree):
    """Coarse analytic algebraic bound for polynomial target path."""
    n,m,d=ground_dimension,edge_count,target_degree
    if min(n,m)<1 or d<0:
        raise ValueError("bad degrees")
    return (n+d)**(m+1)

def five_point():
    edges=((0,3),(3,1),(0,4),(4,2),(1,2),(0,1),(0,2))
    w=(F(2),F(2),F(2),F(2),F(1,10),F(0),F(0))
    return edges,w,transfer(5,edges,w)

if __name__=="__main__":
    e,w,T=five_point()
    for a in ((0,0,0,0,0,-1,F(2,13)),):
        print("second-order activation",contact(T,w,[a],3)[1][0][-1])
    v=(0,-4,-6,5,3,1,0)
    k=[-x for x in mv(square_H(T),v)]
    print("third-order activation",contact(T,w,[k],3)[2][0][-1])
