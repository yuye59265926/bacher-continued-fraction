#!/usr/bin/env python3
"""Directed Dirichlet mixture certificate and occupancy gauge (exact rationals).
Input: n, arcs list (u,v), boundary {v: coordinate array}, weights samples,
optional mix, reference, positive node_scale. With mode="occupancy", replace
each sample by its harmonic-equivalent interior row scaling and ignore old
boundary-outgoing arcs; each interior then receives one ghost unit from a
chosen boundary. Compare raw and equilibrium-balanced blending.
"""
import json
import sys
from fractions import Fraction as F


def frac(x):
    if isinstance(x,(float,bool)):
        raise ValueError("use exact integers or rational strings")
    return F(x)


def inv(A):
    n=len(A)
    M=[list(r)+[F(i==j) for j in range(n)] for i,r in enumerate(A)]
    for i in range(n):
        jj=next((j for j in range(i,n) if M[j][i]),None)
        if jj is None:
            raise ValueError("Dirichlet problem is singular")
        M[jj],M[i]=M[i],M[jj]
        q=M[i][i]
        M[i]=[a/q for a in M[i]]
        for j in range(n):
            if j!=i and M[j][i]:
                q=M[j][i]
                M[j]=[x-q*y for x,y in zip(M[j],M[i])]
    return [r[n:] for r in M]


def norm(x):
    return max(map(abs,x),default=F(0))


def dist(x,y):
    return max((norm([a-b for a,b in zip(s,t)]) for s,t in zip(x,y)),default=F(0))


def strings(x):
    return [str(a) for a in x]


class Network:
    def __init__(self,n,E,B):
        if not isinstance(n,int) or n<1 or not B or any(not 0<=v<n for v in B):
            raise ValueError("invalid graph or boundary")
        self.n=n;self.E=[tuple(e) for e in E];self.B=B
        self.I=[v for v in range(n) if v not in B]
        self.p={v:i for i,v in enumerate(self.I)}
        self.d=len(next(iter(B.values())))
        if not self.d or any(len(b)!=self.d for b in B.values()):
            raise ValueError("inconsistent boundary coordinates")
        if any(u==v or not 0<=u<n or not 0<=v<n for u,v in self.E):
            raise ValueError("invalid arc; parallel arcs are permitted")

    def solve(self,W):
        if len(W)!=len(self.E) or any(w<0 for w in W):
            raise ValueError("invalid arc rates")
        p=self.p;k=len(p);d=self.d
        A=[[F(0)]*k for _ in p]
        R=[[F(0)]*d for _ in p]
        for (u,v),w in zip(self.E,W):
            if u not in p:continue
            i=p[u];A[i][i]+=w
            if v in p:
                A[i][p[v]]-=w
            else:
                for t,val in enumerate(self.B[v]):
                    R[i][t]+=w*val
        H=inv(A)
        if any(x<0 for row in H for x in row):
            raise ValueError("nonpositive Dirichlet inverse")
        U={**self.B,**{v:tuple(sum((a*b[t] for a,b in zip(H[p[v]],R)),F(0))
                              for t in range(d)) for v in self.I}}
        return [U[v] for v in range(self.n)],H

    def budgets(self,W):
        b=[F(0)]*self.n;k=[F(0)]*self.n
        for (u,v),w in zip(self.E,W):
            b[u]+=w;b[v]-=w
            if u in self.p and v in self.B:
                k[u]+=w
        return b,k

    def certify(self,W,c,P,ref):
        X=[self.budgets(w) for w in W]
        q=len(self.I)
        eta=F(0)
        for z,(b,k) in zip(c,X):
            if not z:continue
            for v in self.I:
                if k[v]==0 and b[v]:
                    eta=None
                elif k[v] and eta is not None:
                    eta=max(eta,abs(b[v])/k[v])
        U=[sum((r*w[e] for r,w in zip(c,W)),F(0)) for e in range(len(self.E))]
        h,H=self.solve(U)
        b,k=self.budgets(U)
        Delta=[[[a-t for a,t in zip(y,x)] for y,x in zip(z,ref)] for z in P]
        Fedge=[tuple(sum((r*w[e]*d[v][j] for r,w,d in zip(c,W,Delta)),F(0))
                     for j in range(self.d)) for e,(u,v) in enumerate(self.E)]
        Fvert={v:tuple(sum((r*t[0][v]*d[v][j] for r,t,d in zip(c,X,Delta)),F(0))
                       for j in range(self.d)) for v in self.I}
        eps=max(dist(x,ref) for x,r in zip(P,c) if r)
        out={}
        for v in self.I:
            g={i:(H[self.p[v]][self.p[i]] if i in self.p else F(0))
               for i in range(self.n)}
            assert sum((g[i]*k[i] for i in self.I),F(0))==1
            diff=[g[u]-g[z] for u,z in self.E]
            tv=sum((w*abs(d) for w,d in zip(U,diff)),F(0))
            drift=sum((g[i]*sum((r*abs(b0[i]) for r,(b0,_) in zip(c,X)),F(0))
                       for i in self.I),F(0))
            e=[-sum((d*m[j] for d,m in zip(diff,Fedge)),F(0))+
               sum((g[i]*Fvert[i][j] for i in self.I),F(0)) for j in range(self.d)]
            assert [a-b for a,b in zip(h[v],ref[v])]==e
            T=sum((abs(d)*norm(m) for d,m in zip(diff,Fedge)),F(0))+sum(
                (g[i]*norm(Fvert[i]) for i in self.I),F(0))
            assert norm(e)<=T<=eps*(tv+drift)
            if eta is not None:
                assert tv<=2*q*(1+eta) and drift<=eta
            cuts=[]
            levels=sorted(set(g.values()))
            for a,z in zip(levels,levels[1:]):
                S={i for i in self.I if g[i]>=z}
                Co=sum((w for (i,j),w in zip(self.E,U) if i in S and j not in S),F(0))
                Ci=sum((w for (i,j),w in zip(self.E,U) if i not in S and j in S),F(0))
                lhs=(z-a)*(Co+Ci)+(z+a)*(Co-Ci)
                assert lhs<=2*(v in S)
                cuts.append(str((z-a)*(Co+Ci)))
            assert sum(map(F,cuts),F(0))==tv
            out[str(v)]={"imbalance_amplification":str(drift),
                         "green_arc_variation":str(tv),
                         "edge_and_load_bound":str(T),"cut_terms":cuts}
        bound=None if eta is None else str(eps*(2*q*(1+eta)+eta))
        return {"positions":[strings(x) for x in h],"observed_distance":str(dist(h,ref)),
                "reference_sample_radius":str(eps),"node_certificates":out,
                "mixture_rates":strings(U),"imbalance_budget":None if eta is None else str(eta),
                "uniform_bound":bound}


def analyze(spec):
    n=spec["n"]
    B={int(v):tuple(map(frac,x)) for v,x in spec["boundary"].items()}
    G=Network(n,spec["arcs"],B)
    W=[tuple(map(frac,w)) for w in spec["weights"]]
    if not W:
        raise ValueError("empty sample rates")
    c=list(map(frac,spec.get("mix",[1]*len(W))))
    if len(c)!=len(W) or any(x<0 for x in c) or not sum(c):
        raise ValueError("bad mixture")
    c=[x/sum(c) for x in c]
    P,H=zip(*(G.solve(w) for w in W))
    ref=[tuple(map(frac,x)) for x in spec["reference"]] if "reference" in spec else P[0]
    if len(ref)!=n or any(len(r)!=G.d for r in ref) or any(ref[v]!=b for v,b in B.items()):
        raise ValueError("reference disagrees with boundary")
    if spec.get("mode")=="occupancy":
        if "node_scale" in spec:
            raise ValueError("occupancy supplies its own scale")
        scales=[{v:sum((g[i][j] for i in range(len(G.I))),F(0))
                 for j,v in enumerate(G.I)} for g in H]
        extra=[(min(B),v) for v in G.I]
        Q=Network(n,G.E+extra,B)
        Z=[[w[e]*p[u] if u in G.p else F(0) for e,(u,v) in enumerate(G.E)]+[F(1)]*len(extra)
           for w,p in zip(W,scales)]
        assert all(Q.solve(z)[0]==x for z,x in zip(Z,P))
        out=Q.certify(Z,c,P,ref)
        assert out["imbalance_budget"]=="0"
        out["ghost_arcs"]=[list(e) for e in extra]
        out["occupancy_scales"]=[{str(v):str(a) for v,a in p.items()} for p in scales]
        return out
    p=list(map(frac,spec.get("node_scale",[1]*n)))
    if len(p)!=n or any(x<=0 for x in p):
        raise ValueError("node_scale must be positive")
    Z=[[p[u]*w[e] for e,(u,v) in enumerate(G.E)] for w in W]
    return G.certify(Z,c,P,ref)


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"n":4,"arcs":[[2,3],[3,2],[2,0],[3,1]],
                          "boundary":{"0":[0],"1":[1]},
                          "weights":[[1,1,"1/100","1/100"],[2,1,"1/25","1/50"]],
                          "mode":"occupancy"},indent=2))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))
