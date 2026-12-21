"""Planar trivalent folded-wire obstruction: exact sqrt(3) chart.

Dependency: t-tool-2026-capacitated-grid-contraction.py next to this file.
The abstract graph need not be planar; every output point is in an actual
two-dimensional Euclidean space with c=(x,y) interpreted as (x,sqrt(3)*y).
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-capacitated-grid-contraction.py")))
dot,plus,minus,scale,flow,projections=(A[k] for k in
    ("dot","plus","minus","scale","sink_flow","prescribed_projections"))
D=(1,3)
ZERO=(Q(0),Q(0))
HEX=tuple(scale(Q(1,2),v) for v in ((2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)))
WORD=(0,1,0,5,4,3,2,3)


def wire(color):
    """Eight unit segments, returns to origin; both outer directions equal."""
    if color not in (0,1,2):
        raise ValueError("expected one of three colors")
    f=tuple(HEX[(j+2*color)%6] for j in WORD)
    x=[ZERO]
    for v in f:x.append(plus(x[-1],v))
    assert x[-1]==ZERO and f[0]==scale(-1,f[-1])
    assert all(dot(v,v,D)==1 for v in f)
    assert all(dot(u,v,D)==Q(1,2) for u,v in zip(f,f[1:]))
    return x


def junction_projection(pairs):
    """Two independent turns, or a true balanced three-way 120 degree junction."""
    P=list(pairs)
    if len(P) not in (2,3):raise ValueError("expected turn or true trivalent junction")
    if any(dot(e,e,D)!=1 for e,q in P) or any(
            dot(e,f,D)!=Q(-1,2) for i,(e,q) in enumerate(P) for f,p in P[i+1:]):
        raise ValueError("incorrect angles")
    if len(P)==3 and sum(q for e,q in P)!=0:
        raise ValueError("nonzero sum of projections is impossible at the branch")
    z=projections(P[:2],D)
    assert all(dot(e,z,D)==q for e,q in P)
    return z


def build(vertices,colored_edges,h,rho=Q(1,2),capacity=None):
    """H is simple, cubic and properly edge-3-colored.
    An external h>0 certifies |partial A| >= h min(|A|,n-|A|);
    build uses it as a hypothesis, not as a spectral/deterministic audit.
    Every selected terminal set is audited separately by place().
    """
    V=list(vertices);E=list(colored_edges);n=len(V)
    if not V or len(V)!=len(set(V)):raise ValueError("bad vertex set")
    h,rho=Q(h),Q(rho)
    if not 0<h<=3 or not 0<rho<1:raise ValueError("invalid h/rho")
    P={v:[] for v in V}; seen=set()
    for u,v,c in E:
        if u not in P or v not in P or u==v or frozenset((u,v)) in seen:
            raise ValueError("expected a simple underlying graph")
        seen.add(frozenset((u,v)));P[u].append(c);P[v].append(c)
    if any(sorted(cs)!=[0,1,2] for cs in P.values()):
        raise ValueError("host is not cubically and properly edge colored")
    B={(0,u) for u in V}; X={v:ZERO for v in B}; spine=[]; stubs={}
    for j,(u,v,c) in enumerate(E):
        Y=wire(c);path=[(0,u)]+[(1,j,i) for i in range(1,8)]+[(0,v)]
        for i in range(1,8):
            p=path[i];X[p]=Y[i]
            stubs[p]=plus(minus(Y[i-1],Y[i]),minus(Y[i+1],Y[i]))
            assert dot(stubs[p],stubs[p],D)==1
        spine.extend(zip(path,path[1:]))
    M=(rho*len(stubs)).numerator//(rho*len(stubs)).denominator
    ratio=min(Q(1),Q(len(stubs)-M,n+M))
    upper=Q(23,2)/h+7
    K=-(-(4*upper/ratio)//1) if capacity is None else capacity
    if type(K) is not int or K<0:raise ValueError("bad routing capacity")
    t=Q(1,64*(K+1)**2);s=1/(1-t)
    piv={u:ZERO for u in X}
    for u,v in spine:
        d=minus(X[v],X[u]);assert dot(d,d,D)==1
        piv[u]=plus(piv[u],d);piv[v]=minus(piv[v],d)
    assert all(piv[v]==ZERO for v in B) and all(piv[v]==w for v,w in stubs.items())
    terminals={p:plus(scale(s,minus(X[p],v)),(t*Q(i+1,100*(len(stubs)+1)),Q(0)))
               for i,(p,v) in enumerate(stubs.items())}
    assert len(set(terminals.values()))==len(stubs)
    assert all(dot(p,p,D)<Q(121,4) for p in terminals.values())
    return dict(base=V,baseedges=E,free=X,branch=B,stubs=stubs,spine=spine,targets=terminals,
                t=t,s=s,K=K,M=M,h=h,ratio=ratio,cut_upper=upper)


def place(data,retained):
    """Return a full planar layout and exact lengths squared, plus flow."""
    st=data["stubs"]; X=data["free"];B=data["branch"]; E=data["spine"]
    S=set(retained)
    if not S<=st.keys() or len(S)>data["M"]:
        raise ValueError("selected terminal set outside intended window")
    target=data["targets"]; t=data["t"];s=data["s"];K=data["K"]
    need={v:3 for v in B}|{v:4 for v in S}
    f,good,block=flow(X,E,need,K)
    if not good:raise ValueError(f"insufficient capacity; blocking cut {block!r}")
    P={v:[] for v in X}
    for (u,v),w in f.items():
        a=minus(X[v],X[u])
        P[u].append((a,1+w));P[v].append((scale(-1,a),1-w))
    Z={u:junction_projection(P[u]) for u in X}
    assert all(dot(z,z,D)<=4*(K+1)**2 for z in Z.values())
    Y={u:scale(s,plus(p,scale(t,Z[u]))) for u,p in X.items()}
    L={v:target[v] if v in S else Y[v] for v in st}
    l2={}
    for u,v in E:
        d=minus(Y[v],Y[u])
        l2[u,v]=dot(d,d,D)
    for v,p in L.items():
        d=minus(p,Y[v])
        l2[v,(2,v)]=dot(d,d,D)
    assert all(a<1 for a in l2.values()) and len(l2)==len(E)+len(st)
    return Y|{(2,v):p for v,p in L.items()},l2,f
