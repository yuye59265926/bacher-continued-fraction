"""Cut-expansion -> fixed-terminal obstruction for unit-budget graph layout.
Uses A387 next to this file. Rational simplex chart and single-root terminals.
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy

FLOW=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-capacitated-grid-contraction.py")))
sink_flow=FLOW["sink_flow"]; prescribed_projections=FLOW["prescribed_projections"]
plus,minus,scale,dot=(FLOW[k] for k in ("plus","minus","scale","dot"))


def adjacency(vertices,edges):
    V=list(vertices);E=list(edges);A={v:set() for v in V}
    if len(A)!=len(V):raise ValueError("repeated vertex")
    for u,v in E:
        if u not in A or v not in A or u==v or v in A[u]:
            raise ValueError("invalid simple graph")
        A[u].add(v);A[v].add(u)
    return V,E,A


def square_coloring(vertices,edges):
    """Greedy at most Delta^2+1 colors, distinct over each closed star."""
    V,E,A=adjacency(vertices,edges)
    out={}
    for u in V:
        S=A[u] | {v for w in A[u] for v in A[w]}
        used={out[v] for v in S if v in out}
        c=0
        while c in used:c+=1
        out[u]=c
    return out


def laplacian_gap_certificate(vertices,edges,gap):
    """Positive exact pivots prove lambda_2(L) > gap. Failure is not a
    certificate of strict reverse inequality (the requested gap may be equal).
    """
    V,E,A=adjacency(vertices,edges);g=Q(gap);n=len(V)
    if not n or g<0:raise ValueError("invalid gap")
    H=[[Q(g+1,n)+(len(A[u])-g if u==v else (-1 if v in A[u] else 0))
        for v in V] for u in V]
    piv=[]
    for i in range(n):
        p=H[i][i];piv.append(p)
        if p<=0:return False,piv
        for j in range(i+1,n):
            for k in range(j,n):
                H[j][k]-=H[i][j]*H[i][k]/p
    return True,piv


def build(vertices,edges,M,h=None,color=None,gap=None):
    """Give a certified spectral gap or independently certified h_M >= h>0.
    If only h is given, this routine takes h as a hypothesis, does not prove it.
    """
    V,E,A=adjacency(vertices,edges)
    n=len(V)
    if M<1 or M>=n or not A or min(map(len,A.values()))<1:
        raise ValueError("require 1 <= M < n and no isolated host vertex")
    degree=max(map(len,A.values()))
    if gap is not None:
        good,_=laplacian_gap_certificate(V,E,gap)
        if not good:raise ValueError("strict spectral certificate failed")
        hh=Q(gap)*Q(n-M,n)
        h=hh if h is None else Q(h)
        if h>hh:raise ValueError("claimed h not certified by given gap")
    elif h is None:
        raise ValueError("need a cut-expansion lower bound hypothesis or a strict gap")
    h=Q(h)
    if h<=0 or h>min(map(len,A.values())):
        raise ValueError("invalid expansion lower bound")
    color=square_coloring(V,E) if color is None else dict(color)
    if set(color)!=set(V) or any(len({color[u]}|{color[v] for v in A[u]})!=1+len(A[u]) for u in V):
        raise ValueError("closed-star colors not all distinct")
    colors=list(dict.fromkeys(color[u] for u in V));j={v:i for i,v in enumerate(colors)}
    D=(Q(1,2),)*len(colors)
    X={v:tuple(Q(int(i==j[color[v]])) for i in range(len(colors))) for v in V}
    B={v:tuple(sum(X[w][i]-X[v][i] for w in A[v]) for i in range(len(colors))) for v in V}
    cap=-(-2*degree//h)
    t=Q(1,64*degree*(cap+1)**2);s=1/(1-t/2)
    targets={}
    for i,v in enumerate(V):
        m=dot(B[v],B[v],D)
        assert m==len(A[v])*(len(A[v])+1)//2
        targets[v]=(scale(s,X[v]),scale(-s,B[v]),int(m),t*Q(i+1,100*(n+1)))
    return dict(V=V,E=E,A=A,degree=degree,D=D,X=X,B=B,cap=cap,t=t,s=s,M=M,targets=targets,h=h,
                colors=color,affine_dim=len(colors)-1)


def place(data,retained):
    """Return hub points, symbolic/ordinary leaf points, audited upper squares.
    Hub points have extra coordinate 0; symbolic leaf (a,b,m,z) = (a+b/sqrt(m),z).
    """
    V,E,A=(data[k] for k in ("V","E","A"))
    S=set(retained);T=data["targets"];M=data["M"];D=data["D"];delta=data["degree"]
    if len(S)>M or not S<=set(V):raise ValueError("invalid retained list")
    F,ok,block=sink_flow(V,E,{u:2*delta for u in S},data["cap"])
    if not ok:raise ValueError(f"claimed expansion insufficient; blocking cut {block!r}")
    X=data["X"];B=data["B"];t=data["t"];s=data["s"]
    P={v:[] for v in V}
    for (u,v),f in F.items():
        z=minus(X[v],X[u]);assert dot(z,z,D)==1
        P[u].append((z,Q(1,2)+f))
        P[v].append((scale(-1,z),Q(1,2)-f))
    Z={v:prescribed_projections(P[v],D) for v in V}
    Y={v:scale(s,plus(X[v],scale(t,Z[v])))+(Q(0),) for v in V}
    edge2={(u,v):dot(minus(Y[v][:-1],Y[u][:-1]),minus(Y[v][:-1],Y[u][:-1]),D) for u,v in E}
    leaf={v:T[v] if v in S else Y[v] for v in V}
    leaf2={}
    for v in V:
        if v not in S:
            leaf2[v]=Q(0);continue
        a,b,m,z=T[v]
        w=dot(B[v],Z[v],D)
        assert 2*w<=-3*delta and (2*w)**2>=9*m
        leaf2[v]=s*s*(1-3*t+t*t*dot(Z[v],Z[v],D))+z*z
    assert all(q<1 for q in edge2.values()) and all(q<1 for q in leaf2.values())
    return Y,leaf,edge2,leaf2
