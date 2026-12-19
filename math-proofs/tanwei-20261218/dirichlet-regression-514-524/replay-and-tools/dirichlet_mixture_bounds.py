#!/usr/bin/env python3
"""Exact Dirichlet mixture error certificate for finite undirected networks.
Input JSON: n, edges, boundary (vertex -> rational vector), and weights
(a list of conductance vectors). All positive-support components must meet
the boundary, even if conductances in other edges are zero. Optional:
mix (nonnegative rationals, normalized); reference (complete placement);
radius (choose sample weights by a compactly supported distance bump).
The certificate uses coordinate-max norm, not Euclidean norm.
"""
from fractions import Fraction as F
import json
import sys


def parse(v):
    if isinstance(v,(bool,float)):
        raise ValueError("use exact integers or rational strings")
    return F(v)


def inverse(A):
    n=len(A)
    M=[list(r)+[F(i==j) for j in range(n)] for i,r in enumerate(A)]
    for j in range(n):
        if not M[j][j]:
            raise ValueError("singular Dirichlet matrix")
        z=M[j][j]
        M[j]=[x/z for x in M[j]]
        for i in range(n):
            if i!=j and M[i][j]:
                q=M[i][j]
                M[i]=[x-q*y for x,y in zip(M[i],M[j])]
    return [r[n:] for r in M]


class Graph:
    def __init__(self,spec):
        self.n=spec["n"]
        self.E=[tuple(e) for e in spec["edges"]]
        self.B={int(v):tuple(map(parse,y)) for v,y in spec["boundary"].items()}
        if not isinstance(self.n,int) or self.n<1 or not self.B:
            raise ValueError("bad graph size or empty boundary")
        if any(not 0<=v<self.n for v in self.B):
            raise ValueError("bad boundary vertex")
        self.d=len(next(iter(self.B.values())))
        if not self.d or any(len(z)!=self.d for z in self.B.values()):
            raise ValueError("inconsistent boundary dimension")
        seen=set()
        for u,v in self.E:
            k=tuple(sorted((u,v)))
            if u==v or not 0<=u<self.n or not 0<=v<self.n or k in seen:
                raise ValueError("bad or repeated edge")
            seen.add(k)
        self.I=[v for v in range(self.n) if v not in self.B]
        self.J={v:i for i,v in enumerate(self.I)}

    def solve(self,W,green=False):
        if len(W)!=len(self.E) or any(w<0 for w in W):
            raise ValueError("bad conductance vector")
        j=self.J;k=len(j)
        L=[[F(0)]*k for _ in j]
        M=[[F(0)]*self.d for _ in j]
        for (u,v),w in zip(self.E,W):
            for a,b in ((u,v),(v,u)):
                if a not in j:
                    continue
                L[j[a]][j[a]]+=w
                if b in j:
                    L[j[a]][j[b]]-=w
                else:
                    for t,z in enumerate(self.B[b]):
                        M[j[a]][t]+=w*z
        H=inverse(L)
        P={**self.B,**{v:tuple(sum((x*M[a][j2] for a,x in enumerate(H[j[v]])),F(0))
                               for j2 in range(self.d)) for v in self.I}}
        Q=[P[v] for v in range(self.n)]
        if not green:
            return Q
        K=[]
        for i in range(k):
            def g(v):
                return H[i][j[v]] if v in j else F(0)
            K.append([w*(g(u)-g(v)) for (u,v),w in zip(self.E,W)])
        return Q,K


def vecdiff(a,b):
    return tuple(x-y for x,y in zip(a,b))


def norm(u):
    return max(map(abs,u),default=F(0))


def distance(P,Q):
    return max((norm(vecdiff(p,q)) for p,q in zip(P,Q)),default=F(0))


def analyze(args):
    G=Graph(args)
    W=[tuple(map(parse,w)) for w in args["weights"]]
    if not W:
        raise ValueError("no sample conductances")
    P=[G.solve(w) for w in W]
    p=[tuple(map(parse,x)) for x in args["reference"]] if "reference" in args else P[0]
    if len(p)!=G.n or any(len(x)!=G.d for x in p) or any(p[v]!=x for v,x in G.B.items()):
        raise ValueError("reference disagrees in shape or boundary")
    eps=[distance(q,p) for q in P]
    if "radius" in args:
        if "mix" in args:
            raise ValueError("give either radius or explicit mix")
        b=parse(args["radius"])
        if b<=0:
            raise ValueError("radius must be positive")
        c=[max(F(0),b-z) for z in eps]
    else:
        c=list(map(parse,args.get("mix",[1]*len(W))))
    if len(c)!=len(W) or any(x<0 for x in c) or not sum(c):
        raise ValueError("no positive or invalid mixture coefficients")
    c=[x/sum(c) for x in c]
    U=[sum((a*w[j] for a,w in zip(c,W)),F(0)) for j in range(len(G.E))]
    ans,K=G.solve(U,green=True)
    D=[[vecdiff(vecdiff(q[u],q[v]),vecdiff(p[u],p[v])) for (u,v) in G.E] for q in P]
    a=[]
    for j,w in enumerate(U):
        a.append(tuple(sum((t*z[j]*d[j][i] for t,z,d in zip(c,W,D)),F(0))/w if w else F(0)
                       for i in range(G.d)))
    budgets=list(map(norm,a))
    B=[sum((abs(t)*d for t,d in zip(row,budgets)),F(0)) for row in K]
    for i,v in enumerate(G.I):
        assert vecdiff(ans[v],p[v])==tuple(
            sum((t*z[j] for t,z in zip(K[i],a)),F(0)) for j in range(G.d))
        assert max(map(abs,K[i]),default=F(0))<=1 and sum(map(abs,K[i]))<=len(G.I)
    T=sum(sorted(budgets,reverse=True)[:len(G.I)],F(0))
    dist=distance(ans,p)
    Z=max(e for e,w in zip(eps,c) if w)
    assert dist<=max(B,default=F(0))<=T<=2*len(G.I)*Z
    out={"mix":list(map(str,c)),"mixed_weights":list(map(str,U)),
         "sample_distances":list(map(str,eps)),"positions":[list(map(str,p)) for p in ans],
         "observed_distance":str(dist),"edge_budgets":list(map(str,budgets)),
         "green_bounds":{str(v):str(b) for v,b in zip(G.I,B)},
         "top_edge_bound":str(T),"uniform_bound":str(2*len(G.I)*Z)}
    if args.get("include_currents",False):
        out["green_currents"]={str(v):list(map(str,row)) for v,row in zip(G.I,K)}
    return out


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"n":5,"edges":[[0,2],[0,4],[1,2],[1,4],[2,3],[3,4]],
                          "boundary":{"0":[0],"1":[1]},
                          "weights":[[2,2,1,2,2,1],[1,2,2,2,1,1]]},indent=2))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))
