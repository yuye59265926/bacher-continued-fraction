"""Cold replay for #877. Standard library; A400 and its named siblings."""
from pathlib import Path
from collections import deque
from fractions import Fraction as Q
import runpy
T=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-stretched-binary-terminal-profile.py")))


def main():
    layouts=real_edges=balls=0
    profiles=[([8],0),([20,8,14],0),([14,14,20,26],0),([74],1),
              (T["rho_lengths"](Q(2),4)[::-1],2),
              (T["rho_lengths"](Q(4),3)[::-1],4),
              (T["rho_lengths"](Q(3,2),4)[::-1],Q(3,2))]
    for q,rho in profiles:
        d=T["build"](q);W=d["weights"];m=d["m"];O=d["order"];P=d["permanent"]
        H=d["height"];K=d["K"];s=d["s"];t=d["t"];M=d["M"];X=d["X"];B=d["support"]
        assert K==16*sum(q) and s-t/100>1+t/3
        D,add,sub,sc,dot=(T[k] for k in ("D","add","sub","sc","dot"))
        g={v:T["Z"] for v in X}
        for (u,v),w in W.items():
            a=sub(X[v],X[u]);g[u]=add(g[u],sc(w,a));g[v]=sub(g[v],sc(w,a))
        for v,(a,b,z) in d["targets"].items():
            assert sc(-s/m[v],g[v])==b and dot(b,b,D)==s*s*z
            assert a[1]==s*X[v][1] and 0<a[0]-s*X[v][0]<t/100
            assert dot(X[v],X[v],D)<=16 and s*5+t/100<Q(11,2)
        for u in P:assert g[u]==T["Z"]
        assert M==len(B)//2 and len(P)+len(d["targets"])==len(X)
        # Subtree envelope independently compute all totals in one reverse pass.
        lower={v:u for u,v in W};vol=dict(m);mass=dict.fromkeys(X,0)
        for u in B:mass[u]=Q(1,len(B))
        for v in reversed(O[1:]):
            u=lower[v];mu=Q(1,2**d["levels"][u,v])
            assert vol[v]<=4*sum(q)*mu and mass[v]<=mu
            vol[u]+=vol[v];mass[u]+=mass[v]
        assert vol[O[0]]<=4*sum(q) and mass[O[0]]==1
        U=list(d["targets"]);Bset=set(B)
        # Cluster on either child, distributed turns, early turns, and no pins.
        tests=[[],B[:M],B[-M:],B[::2],B[1::2],U[:M],U[-M:]]
        for r in tests:
            S=set(r)
            Y,leaves,edge2,F=T["place"](d,S)
            assert all(0<=x<1 for x in edge2.values())
            div=dict.fromkeys(X,Q(0))
            for (u,v),f in F.items():
                div[u]+=f;div[v]-=f
            assert all(div[v]==-m[v] for v in P)
            assert all(div[v]==-2*m[v] for v in S)
            assert all(div[v]>=0 for v in Bset-S)
            assert all(not div[v] for v in set(X)-set(P)-S-Bset)
            assert all(leaves[v]==Y[v] for v in leaves.keys()-S)
            layouts+=1;real_edges+=len(W)+len(leaves)
        try:T["route"](d,B[:M+1])
        except ValueError:pass
        else:raise AssertionError("bad cardinality accepted")
        if not rho:continue
        adj={v:[] for v in X}|{(2,v):[] for v in d["targets"]}
        for u,v in list(W)+[(v,(2,v)) for v in d["targets"]]:
            adj[u].append(v);adj[v].append(u)
        assert max(map(len,adj.values()))<=3 and sum(map(len,adj.values()))==2*(len(adj)-1)
        sample=[O[i] for i in range(0,len(O),max(1,len(O)//11))]
        sample+=[(2,v) for v in B[::max(1,len(B)//7)]]
        for center in sample:
            dist={center:0};queue=deque([center])
            while queue:
                u=queue.popleft()
                for v in adj[u]:
                    if v not in dist:dist[v]=dist[u]+1;queue.append(v)
            assert len(dist)==len(adj)
            for R in sorted({1,2,max(q)-1,max(q),min(q),sum(q)+1}):
                a=tuple(reversed(q));j=sum(x<=R for x in a)
                Bn=sum(x<=R for x in dist.values())
                Vj=sum(2**(j-i)*a[i] for i in range(j))
                bound=6*R if rho==1 else 4*(Vj+1)+50*R
                assert 0<Bn<=bound
                balls+=1
    print("cold #877: profiles",len(profiles),"strict layouts",layouts,
          "actual unit edges",real_edges,"metric balls",balls)


if __name__=="__main__":main()
