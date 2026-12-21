"""Sharp subcubic planar tree obstruction with dyadic force changes.
Direct dependencies A389 (folded wire) and A398 (radical arithmetic); these
use A387 and A395. Output lives in the exact chart (x,sqrt(3)y).
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy
P=Path(__file__)
A=runpy.run_path(str(P.with_name("t-tool-2026-planar-folded-wire.py")))
B=runpy.run_path(str(P.with_name("t-tool-2026-weighted-binary-tree-helly.py")))
F=B["A"]["weighted_flow"]
D=A["D"];Z=A["ZERO"]
plus,sub,scale,dot,junction=(A[k] for k in ("plus","minus","scale","dot","junction_projection"))


def heap(M):
    """Complete binary host, dyadic depths, and proper three-edge coloring."""
    if type(M) is not int or M<1:raise ValueError("positive integer M")
    h=(2*M-1).bit_length();L=(M-1).bit_length()+2
    V=list(range((1<<(h+1))-1))
    mu={v:Q(1,1<<((v+1).bit_length()-1)) for v in V}
    children={};C={};E=[]
    for v in V:
        sons=[u for u in (2*v+1,2*v+2) if u in mu]
        children[v]=sons
        exclude=C.get(v,-1)
        choices=[i for i in range(3) if i!=exclude]
        for (u,i) in zip(sons,choices):
            C[u]=i;E.append((v,u,i))
    return V,E,mu,L,h,children


def build(M):
    V,E,mu,L,h,C=heap(M)
    K=180*L;t=Q(1,64*(K+1)**2);s=1/(1-t/2)
    X={(0,v):Z for v in V}; W={};chains={}
    for j,(v,w,i) in enumerate(E):
        P=[(0,v)]+[(1,j,r) for r in range(1,8)]+[(0,w)]
        Y=A["wire"](i)
        chains[v,w]=P
        for v0,y in zip(P,Y,strict=True):X[v0]=y
        for p,(v0,w0) in enumerate(zip(P,P[1:])):
            W[v0,w0]=mu[v] if p<7 else mu[w]
    dirs={v:[] for v in X};S={v:Z for v in X};m={v:Q(0) for v in X}
    for (v,w),c in W.items():
        b=sub(X[w],X[v]);assert dot(b,b,D)==1
        dirs[v].append(b);dirs[w].append(scale(-1,b))
        S[v]=plus(S[v],scale(c,b));S[w]=sub(S[w],scale(c,b))
        m[v]+=c;m[w]+=c
    permanent={v:m[v] for v in X if len(dirs[v])==3}
    assert all(v[0]==0 and S[v]==Z and m[v]==3*mu[v[1]] for v in permanent)
    candidates=set(X)-permanent.keys()
    Y={};delta=t/100;n=len(candidates)
    for j,v in enumerate((u for u in X if u in candidates),1):
        a=scale(s,X[v]);b=scale(-s,S[v]);root=dot(S[v],S[v],D)
        assert Q(0)<root<=m[v]*m[v]
        for i in list(range(j,n+1))+list(range(1,j)):
            ans=(plus(a,(delta*Q(i,n+1),Q(0))),b,root)
            if not any(B["same_point"](ans,w) for w in Y.values()):
                Y[v]=ans;break
        else:raise ArithmeticError("one forbidden shift per other point")
    return dict(M=M,K=K,t=t,s=s,X=X,weights=W,load=S,m=m,targets=Y,permanent=permanent,
                dyadic=mu,host_edges=E,depth=h,log_bound=L,chains=chains)


def binary_flow(data,selected):
    R=set(selected);m=data["m"];T=data["targets"]
    if len(R)>data["M"] or not R<=T.keys():
        raise ValueError("selected terminal parents exceed guarantee")
    need=data["permanent"]|{v:2*m[v] for v in R}
    W=data["weights"]
    g,U=F(data["X"],{e:data["K"]*w for e,w in W.items()},need)
    if g is None:raise ValueError(f"insufficient capacity; exact blocking cut {U!r}")
    return g


def place(d,selected):
    R=set(selected);T=d["targets"];X=d["X"];W=d["weights"];t=d["t"];s=d["s"]
    F0=binary_flow(d,R);P={v:[] for v in X}
    for (v,w),f in F0.items():
        b=sub(X[w],X[v]);p=f/W[v,w]
        P[v].append((b,1+p));P[w].append((scale(-1,b),1-p))
    Z0={v:scale(q[0][1],q[0][0]) if len(q)==1 else junction(q) for v,q in P.items()}
    Y={v:scale(s,plus(x,scale(t,Z0[v]))) for v,x in X.items()}
    edge2={(v,w):dot(sub(Y[w],Y[v]),sub(Y[w],Y[v]),D) for v,w in W}
    leaves={v:T[v] if v in R else Y[v] for v in T}
    for v in R:
        a,b,m=T[v];w=sub(Y[v],a)
        assert B["linear_radical_sign"](dot(w,w,D)+dot(b,b,D)/m-1,-2*dot(w,b,D),m)<0
    assert all(q<1 for q in edge2.values())
    return Y,leaves,edge2
