#!/usr/bin/env python3
"""Exact phase-completion test and quantitative ellipse incompatibility bound.

JSON stdin: n, edges [[u,v,principal_angle_in_units_pi],...], optional tree
(list of edge IDs, n-1 edges). Connected loopless multigraph. Input angles are
rational fractions of pi in [0,1]; target correlations are their cosines.
Enumerates tree signs exactly. No semidefinite program is solved.
Bounds concern sum E[(Z_i**2+Z_j**2-2*r*Z_i*Z_j-(1-r**2))**2], with
each Z_i having standard arcsine law on [-1,1].
"""
from fractions import Fraction as F
from itertools import product
import sys
import json

def wrap(x):
    u=x%2
    return min(u,2-u)

def certificate(n,edges,tree=None):
    if type(n) is not int or n<2: raise ValueError("connected graph needs at least two vertices")
    E=[]
    for u,v,a in edges:
        a=F(a)
        if type(u) is not int or type(v) is not int or not (0<=u<n and 0<=v<n) or u==v:
            raise ValueError("each edge needs two distinct valid vertices")
        if not 0<=a<=1: raise ValueError("principal angles are in [0,pi]")
        E.append((u,v,a))
    if tree is None: ids=list(range(len(E)))
    else:
        ids=list(tree)
        if len(ids)!=n-1 or len(set(ids))!=n-1 or any(type(i) is not int or not 0<=i<len(E) for i in ids):
            raise ValueError("tree must contain n-1 distinct valid edge IDs")
    G=[[] for _ in range(n)]
    for i in ids:
        u,v,a=E[i]; G[u].append((v,a,i)); G[v].append((u,a,i))
    R=[]; todo=[0]; seen={0}
    for u in todo:
        for v,a,i in G[u]:
            if v not in seen:
                seen.add(v);todo.append(v);R.append((u,v,a,i))
    if len(seen)!=n: raise ValueError("the supplied graph/tree must be connected")
    # Degenerate tree edges have only one distinct sign; use the real count.
    idx=[e for e,(_,_,a,_) in enumerate(R) if a not in (0,1)]
    N=2**len(idx)
    minerr=None; phi=None; dist=None
    chords=[i for i in range(len(E)) if i not in {j for u,v,a,j in R}]
    for signs in product((-1,1),repeat=len(idx)):
        sign=dict(zip(idx,signs))
        ph=[F(0)]*n
        for i,(u,v,a,j) in enumerate(R): ph[v]=(ph[u]+sign.get(i,1)*a)%2
        errs=[(abs(wrap(ph[E[i][0]]-ph[E[i][1]])-E[i][2]),E[i][2]) for i in chords]
        gap=max((d for d,a in errs),default=F(0))
        cosbound=max((max(2*d*d,2*min(a,1-a)*d) for d,a in errs),default=F(0))
        if minerr is None or gap<minerr: minerr,phi=gap,ph
        dist=cosbound if dist is None else min(dist,cosbound)
        if minerr==0: break
    broad=(dist/(96*n*N*N))**8/2
    sine=min(2*min(a,1-a) for u,v,a,j in R)
    nondeg=F(0)
    if sine and dist:
        band=F(1,8*N*n)
        err=band**3*sine**2*dist/(8192*n*N*N)
        nondeg=3*err*err/4
    return {"phase_completion":minerr==0,
            "spanning_tree_edge_ids":[j for u,v,a,j in R],
            "number_of_distinct_tree_signs":N,
            "best_tree_phase_in_units_pi":phi,
            "best_tree_angular_error_in_units_pi":minerr,
            "best_tree_cosine_error_lower":dist,
            "degeneracy_safe_sum_ellipse_residual_sq_lower":broad,
            "nondegenerate_tree_sum_ellipse_residual_sq_lower":nondeg,
            "sum_ellipse_residual_sq_lower":max(broad,nondeg)}

def cv(v):
    if isinstance(v,F):return str(v)
    if isinstance(v,list):return [cv(x) for x in v]
    if isinstance(v,dict):return {k:cv(x) for k,x in v.items()}
    return v

def main():
    request=json.load(sys.stdin,parse_float=F)
    print(json.dumps(cv(certificate(**request)),indent=2))

if __name__=="__main__":
    main()
