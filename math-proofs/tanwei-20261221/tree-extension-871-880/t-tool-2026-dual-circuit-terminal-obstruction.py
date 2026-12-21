"""Finite minimum-circuit obstruction for the polygonal/polyhedral replay.
Target N(x)=max(max_i |x_i|, |sum x_i|) in dimension m-1, m>=3.
Needs neighboring A395 for exact rational flow. Written theorem covers any
finite-dimensional non-cube norm, while this exact compiler is this subclass.
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-property-a-terminal-certificate.py")))
flow=A["weighted_flow"]


def add(x,y):return tuple(a+b for a,b in zip(x,y,strict=True))
def mul(t,x):return tuple(t*a for a in x)
def sub(x,y):return add(x,mul(-1,y))
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
def norm(x):return max(*(abs(a) for a in x),abs(sum(x)))


def facets(m):
    d=m-1
    g=[tuple(int(i==j) for i in range(d)) for j in range(d)]+[(-1,)*d]
    u=[tuple(Q(1) if i==j else Q(-1,d) for i in range(d)) for j in range(d)]+[(Q(-1,d),)*d]
    for i,v in enumerate(u):
        assert norm(v)==dot(g[i],v)==1
        assert all(abs(dot(g[j],v))<=Q(1,d) for j in range(m) if j!=i)
    return g,u


def build(vertices,colored_edges,m):
    """Simple m-regular properly edge-colored base, symmetric cut h>=1/12.
    The expansion bound here is a hypothesis, not inferred from examples.
    """
    if m<3:raise ValueError("no nontrivial circuit")
    V=list(vertices);E=list(colored_edges);B={(0,v) for v in V}
    if len(B)!=len(V) or not V:raise ValueError("bad vertices")
    G,U=facets(m);Z=(Q(0),)*(m-1)
    C={v:[] for v in V}; seen=set()
    for u,v,c in E:
        e=frozenset((u,v))
        if u not in C or v not in C or u==v or e in seen:
            raise ValueError("not a simple base")
        C[u].append(c);C[v].append(c);seen.add(e)
    if any(sorted(cs)!=list(range(m)) for cs in C.values()):
        raise ValueError("not a properly colored regular base")
    X={v:Z for v in B};spine=[];ports={v:{} for v in B};sizes={}
    for j,(u,v,c) in enumerate(E):
        b=(c+1)%m;a=(c+2)%m
        seq=((1,c),(-1,a),(1,c),(-1,b),(1,a),(-1,c),(1,b),(-1,c))
        P=[(0,u)]+[(1,j,i) for i in range(1,8)]+[(0,v)]
        x=Z
        for i,(s,k) in enumerate(seq):
            p,q=P[i:i+2]
            z=mul(s,U[k]);x=add(x,z)
            if i==7:assert x==Z
            X[q]=x;spine.append((p,q))
            ports.setdefault(p,{})[k]=(s,q)
            ports.setdefault(q,{})[k]=(-s,p)
        sizes[j]=tuple(P)
    leaves={};targets_base={};sign={}
    for v,cs in ports.items():
        s0={s for s,q in cs.values()}
        assert len(s0)==1
        s=next(iter(s0));sign[v]=s
        if v in B:
            assert len(cs)==m
            continue
        assert len(cs)==2
        ls={}
        for j in range(m):
            if j not in cs:
                w=(2,v,j);ls[j]=w
                targets_base[w]=add(X[v],mul(s,U[j]))
        leaves[v]=ls
    K=60*m+30;t=Q(1,64*m*(1+m*K));s=1/(1-t/4)
    targets={w:add(mul(s,p),(t*Q(i+1,100*(1+len(targets_base))),)+(Q(0),)*(m-2))
             for i,(w,p) in enumerate(targets_base.items())}
    assert len(set(targets.values()))==len(targets)
    return dict(V=V,E=E,X=X,spine=spine,ports=ports,paths=sizes,leaf=leaves,branch=B,
                m=m,G=G,U=U,targets=targets,base_targets=targets_base,sign=sign,s=s,t=t,K=K,
                max_selected=len(targets)//2)



def circuit_projection(q,sign):
    """All m projections for the signed standard circuit, or strict rejection."""
    a=tuple(map(Q,q))
    if len(a)<3 or sign not in (-1,1) or sum(a)!=0:
        raise ValueError("incompatible signed circuit projections")
    return tuple(sign*v for v in a[:-1])


def place(d,retained):
    """Full exact polyhedral layout, preserving arbitrary retained terminal labels."""
    S=set(retained);X=d["X"];P=d["targets"];L=d["leaf"];m=d["m"]
    if not S<=P.keys() or len(S)>d["max_selected"]:
        raise ValueError("outside selected terminal window")
    full={v for v,ls in L.items() if set(ls.values())<=S}
    D={v:1 for v in d["branch"]|full}
    F,R=flow(X,{e:d["K"] for e in d["spine"]},D)
    if F is None:raise ValueError(f"true blocking cut {R!r}")
    out=F|{(v,u):-z for (u,v),z in F.items()}
    z={}
    for v,port in d["ports"].items():
        q={j:1+m*out[v,w] for j,(sg,w) in port.items()}
        keep={j for j,w in L.get(v,{}).items() if w in S}
        free=L.get(v,{}).keys()-keep
        q.update({j:1 for j in keep})
        if free:
            j=min(free)
            q.update({i:0 for i in free})
            q[j]=-sum(q.values())
        assert set(q)==set(range(m)) and sum(q.values())==0
        z[v]=circuit_projection((q[j] for j in range(m)),d["sign"][v])
        assert all(dot(mul(d["sign"][v],g),z[v])==q[j] for j,g in enumerate(d["G"]))
        assert norm(z[v])<=m*(1+m*d["K"])
    y={v:mul(d["s"],add(p,mul(d["t"],z[v]))) for v,p in X.items()}
    edge=d["spine"]+[(v,w) for v,ls in L.items() for w in ls.values()]
    for v,ls in L.items():
        for w in ls.values():y[w]=P[w] if w in S else y[v]
    ell={(v,w):norm(sub(y[w],y[v])) for v,w in edge}
    assert all(c<1 for c in ell.values())
    return y,ell
