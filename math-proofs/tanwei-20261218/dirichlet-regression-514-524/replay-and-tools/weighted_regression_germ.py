#!/usr/bin/env python3
"""Exact local model of unconstrained positive-weight row regression.
Input A,b,point (an exact achievable point), optional u (coordinates in
the returned E basis) and local_weights (one per zero residual row).
Requires residual_sign_cells.py. The model is valid within its certified
u radius, not a global approximation or a numerical homology computation.
"""
import json
import sys
from fractions import Fraction as F
from itertools import combinations
from residual_sign_cells import Spec, dot, fmt, solve, frac, v


def bases(A,n):
    P={};E=[]
    for r in A:
        x=list(r)
        for j,b in sorted(P.items()):
            if x[j]:
                q=x[j];x=[a-q*c for a,c in zip(x,b)]
        j=next((i for i,a in enumerate(x) if a),None)
        if j is not None:
            q=x[j];P[j]=[a/q for a in x];E.append(r)
    L=[]
    for i in range(n):
        if i in P:continue
        x=[F(0)]*n;x[i]=1
        for j,b in sorted(P.items(),reverse=True):
            x[j]=-sum((b[k]*x[k] for k in range(j+1,n)),F(0))
        L.append(tuple(x))
    return E,L


def maximum_embedding_norm(B,D,E,L,n):
    q=len(L);r=len(E)
    K=F(0);bases=0
    for C in combinations(range(len(B)),q):
        T=[B[i] for i in C]
        if solve(T,[F(0)]*q) is None:continue
        S=[solve(T,[-D[i][j] for i in C]) for j in range(r)]
        inf=max((sum((abs(e[k]+sum((x*v[k] for x,v in zip(z,L)),F(0)))
                      for e,z in zip(E,S)),F(0)) for k in range(n)),default=F(0))
        K=max(K,inf);bases+=1
    if not bases:raise AssertionError("zero row projections must span L")
    return K,bases


def analyze(D):
    if D.get("C") or "support" in D:
        raise ValueError("unconstrained full independent weights only")
    S=Spec(D)
    p=v(D["point"])
    exact=S.query(p)
    if not exact["feasible"]:
        return {"base_achievable":False,"obstruction":exact}
    r=[dot(a,p)-b for a,b in zip(S.A,S.b)]
    N=[i for i,z in enumerate(r) if z]
    Z=[i for i,z in enumerate(r) if not z]
    E,L=bases([S.A[i] for i in N],S.n)
    B=[tuple(dot(S.A[i],z) for z in L) for i in Z]
    F0=[tuple(dot(S.A[i],z) for z in E) for i in Z]
    delta=min((abs(r[i])/(2*sum(map(abs,S.A[i]))) for i in N if any(S.A[i])),default=F(1))
    K,num=maximum_embedding_norm(B,F0,E,L,S.n)
    radius=delta/K if K else None
    result={"base_achievable":True,"regular_ambient_interior":len(E)==S.n,
            "nonzero_rows":N,"zero_rows":Z,"rank_of_nonzeros":len(E),
            "E_basis":list(map(fmt,E)),"L_basis":list(map(fmt,L)),
            "projected_design":list(map(fmt,B)),"projected_response_map_minus":list(map(fmt,F0)),
            "embedding_operator_bound":str(K),"independent_projected_bases":num,
            "u_radius":None if radius is None else str(radius)}
    if "u" not in D:return result
    u=v(D["u"]);W=v(D.get("local_weights",[1]*len(Z)))
    if len(u)!=len(E) or len(W)!=len(Z) or any(w<=0 for w in W):
        raise ValueError("wrong u dimension or nonpositive projected weights")
    if radius is not None and max(map(abs,u),default=0)>radius:
        raise ValueError("u outside certified local radius")
    q=len(L);Y=[-dot(a,u) for a in F0]
    M=[[sum((w*a[j]*a[k] for w,a in zip(W,B)),F(0)) for k in range(q)] for j in range(q)]
    y=[sum((w*a[j]*b for w,a,b in zip(W,B,Y)),F(0)) for j in range(q)]
    v0=solve(M,y)
    shift=[sum((z*a[k] for z,a in zip(u,E)),F(0))+sum((z*a[k] for z,a in zip(v0,L)),F(0))
           for k in range(S.n)]
    x=[a+b for a,b in zip(p,shift)]
    cert=S.query(x)
    assert cert["feasible"] and all((dot(S.A[i],x)-S.b[i])*r[i]>0 for i in N)
    result.update(v_coordinates=fmt(v0),generated_point=fmt(x),global_weight_certificate=cert)
    return result


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"A":[[1,0],[1,0],[1,1],[1,-1]],"b":[-1,1,0,0],
                          "point":[0,0],"u":["1/10"],"local_weights":[1,3]}))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))
