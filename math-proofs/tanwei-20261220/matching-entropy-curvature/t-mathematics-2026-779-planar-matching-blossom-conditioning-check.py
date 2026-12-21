"""Independent graph enumeration and exact covariance author replay."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import runpy

if "graph" not in globals():
    api=runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-planar-matching-blossom-conditioning.py")))
    graph=api["graph"]; covariance=api["covariance"]
    mode_certificate=api["mode_certificate"]; law_parameters=api["law_parameters"]
    local_certificate=api["local_certificate"]; block_laws=api["block_laws"]
    dot=api["dot"]


def count(n,E, covariance_too):
    # Branch on fixed least vertex, not the public tool's minimum-degree search.
    adj=[[] for _ in range(n)]
    for i,(a,b) in enumerate(E):
        adj[a].append((b,i)); adj[b].append((a,i))
    cut={i for i,(a,b) in enumerate(E) if (a<3)!=(b<3)}
    cuts=[0]*4; row=[0]*len(E)
    C=[[0]*len(E) for _ in E] if covariance_too else None
    def dfs(mask, chosen):
        if not mask:
            s=sum(i in cut for i in chosen); cuts[s]+=1
            for i in chosen:
                row[i]+=1
            if C is not None:
                for i in chosen:
                    for j in chosen:
                        C[i][j]+=1
            return
        low=mask&-mask;v=low.bit_length()-1
        for w,i in adj[v]:
            if mask>>w&1:
                chosen.append(i)
                dfs(mask^low^(1<<w),chosen)
                chosen.pop()
    dfs((1<<n)-1,[])
    den=sum(cuts)
    mu=tuple(F(a,den) for a in row)
    if C is None:
        return cuts,mu,None
    c=tuple(tuple(F(x,den)-mu[i]*mu[j] for j,x in enumerate(row))
            for i,row in enumerate(C))
    return cuts,mu,c


def rank(A):
    z=[list(map(F,a)) for a in A];i=0
    for j in range(len(z[0])):
        q=next((q for q in range(i,len(z)) if z[q][j]),None)
        if q is None:
            continue
        z[i],z[q]=z[q],z[i]
        for k in range(i+1,len(z)):
            if z[k][j]:
                w=z[k][j]/z[i][j]
                for t in range(j,len(z[0])):
                    z[k][t]-=w*z[i][t]
        i+=1
        if i==len(z):
            break
    return i


def check_graph(n,E):
    adj=[[] for _ in range(n)]
    assert len(E)==len(set(E))==3*n//2
    for i,(a,b) in enumerate(E):
        assert a<b
        adj[a].append((b,i)); adj[b].append((a,i))
    assert {len(a) for a in adj}=={3}
    for e in (-1,*range(len(E))):
        visited={0}; stack=[0]
        while stack:
            v=stack.pop()
            for w,i in adj[v]:
                if i!=e and w not in visited:
                    visited.add(w);stack.append(w)
        assert len(visited)==n


def exact_projection(m,E,blocks,wires,tri,C):
    basis,d,e,kappa=local_certificate()
    assert kappa==F(14,19) and all(dot(e,a)==0 for a in basis)
    V=[]
    for i in range(3):
        v=[F(0)]*len(E)
        for ks in blocks[i]:
            for j,k in enumerate(ks):
                v[k]=e[j]
        for k in wires[i]:
            v[k]=F(1)
        for j,ks in enumerate(tri):
            for k in ks:
                v[k]=F(int(i==j))-F(1,2)
        V.append(v)
    cert=mode_certificate(m)
    z=tuple(sum(v[i] for v in V) for i in range(len(E)))
    dis=tuple(a-b for a,b in zip(V[0],V[1]))
    for v,s in ((z,cert["compressed_small"]),(dis,cert["compressed_other"])):
        assert sum(v[i]*dot(C[i],v) for i in range(len(v)))/dot(v,v)==s
    cut=[int((i<3)!=(j<3)) for i,j in E]
    projected=[v*3/dot(z,z) for v in z]
    assert dot(projected,projected)==cert["projected_cut_norm2"]
    assert all(dot(cut,v)==dot(projected,v) for v in V)


def main():
    full,external=block_laws()
    assert (len(full),len(external))==(5,3)
    basis,d,e,kappa=local_certificate()
    assert len(basis)==3 and kappa==F(14,19)
    assert rank([*basis,*(tuple(a-b for a,b in zip(v,external[0]))
                         for v in external)])==3
    denoms=[]
    for m in (1,2):
        n,E,blocks,wires,tri=graph(m)
        check_graph(n,E)
        cnt,mu,raw=count(n,E,m==1)
        Z,A,B,p,r=law_parameters(m)
        denoms.append(Z)
        assert cnt==[0,3*A,0,B] and min(mu)>=F(1,5) and max(mu)<=F(2,3)
        assert covariance(m,False)==mu
        mu2,C=covariance(m)
        assert mu2==mu
        if raw is not None:
            assert C==raw
        assert rank(C)==9*m+3
        cut=[int((i<3)!=(j<3)) for i,j in E]
        assert sum(cut[i]*dot(C[i],cut) for i in range(len(E)))==4*p*(1-p)
        exact_projection(m,E,blocks,wires,tri,C)
    for m in (3,4,8,16,32,64):
        n,E,blocks,wires,tri=graph(m)
        mu=covariance(m,False)
        assert min(mu)>=F(1,5) and max(mu)<=F(2,3)
        cert=mode_certificate(m)
        assert cert["rank"]==9*m+3 and cert["kappa"]==F(14,19)
        p=law_parameters(m)[3]
        assert F(m,2)*p<cert["compressed_small"]<5*m*p
    print("PASS: full independent graph enumeration m=1,2 with",
          denoms, "matchings; exact covariance/rank, projection, edge bounds,",
          "and chain tail checks up to m=64.")

if __name__=="__main__":
    main()
