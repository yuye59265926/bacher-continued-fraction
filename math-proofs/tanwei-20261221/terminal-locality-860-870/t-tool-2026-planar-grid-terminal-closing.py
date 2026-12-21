"""Planar-target sharp terminal obstructions on induced square-grid subgraphs.
Uses neighboring A389 (planar turns) and its A387 dependency. All outputs exact
in the Euclidean chart (x, sqrt(3)*y); both domain and target are 2-dimensional.
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-planar-folded-wire.py")))
A0=A["A"]
D=A["D"];Z0=A["ZERO"]
plus,minus,scale,dot=(A[k] for k in ("plus","minus","scale","dot"))
brick=A0["brick"];ceilroot=A0["root_ceil"];shift=A0["shift"]



def batch_flow(vertices, edges, demand, limit):
    """Integral free-supply net flow, blocking paths without recursive depth."""
    V=list(vertices);edges=list(edges);N=len(V);ids={v:i for i,v in enumerate(V)}
    if (len(ids)!=N or not demand.keys()<=ids.keys() or type(limit) is not int or limit<0
        or any(type(q) is not int or q<1 for q in demand.values())
        or any(u not in ids or v not in ids or u==v for u,v in edges)
        or len({frozenset(e) for e in edges})!=len(edges)):
        raise ValueError("invalid simple graph/capacity/requirements")
    adj=[[] for _ in range(N+2)]; source=N;sink=N+1; r=[]
    quota=sum(demand.values())
    def arc(u,v,c,rev=0):
        j=len(r);adj[u].append((v,j));adj[v].append((u,j+1))
        r.extend((c,rev))
        return j
    indices=[arc(ids[u],ids[v],limit,limit) for u,v in edges]
    for u in V:
        if u in demand:arc(ids[u],sink,demand[u])
        else:arc(source,ids[u],quota)
    sent=0
    while sent<quota:
        lev=[-1]*(N+2);lev[source]=0
        q=[source]
        for u in q:
            for v,j in adj[u]:
                if r[j]>0 and lev[v]<0:lev[v]=lev[u]+1;q.append(v)
        if lev[sink]<0:
            W={u for u in demand if lev[ids[u]]<0}
            assert sum(demand[u] for u in W)>limit*sum((u in W)!=(v in W) for u,v in edges)
            return None,W
        ptr=[0]*(N+2)
        while sent<quota:
            S=[source];P=[]
            while S and S[-1]!=sink:
                u=S[-1]
                while ptr[u]<len(adj[u]):
                    v,j=adj[u][ptr[u]]
                    if r[j]>0 and lev[v]==lev[u]+1:break
                    ptr[u]+=1
                if ptr[u]==len(adj[u]):
                    lev[u]=-1;S.pop()
                    if P:P.pop()
                    if S:ptr[S[-1]]+=1
                else:
                    S.append(v);P.append(j)
            if not S:break
            d=min(quota-sent,min(r[j] for j in P))
            assert d>0
            for j in P:r[j]-=d;r[j^1]+=d
            sent+=d
    F={e:limit-r[i] for e,i in zip(edges,indices,strict=True)}
    out={u:0 for u in V}
    for (u,v),f in F.items():
        assert abs(f)<=limit
        out[u]+=f;out[v]-=f
    assert all(out[v]==-q for v,q in demand.items())
    assert all(out[v]>=0 for v in V if v not in demand)
    return F,None


def padded_wire(color):
    pts=A["wire"](color)
    d=pts[1]
    ds=[d]*3+[minus(y,x) for x,y in zip(pts,pts[1:])]+[scale(-1,d)]*3
    Y=[Z0]
    for f in ds:Y.append(plus(Y[-1],f))
    assert Y[-1]==Z0 and len(Y)==15
    return Y


def build(n,M):
    """Return labeled graph, exact fixed targets and routing metadata."""
    if M<1 or n<10*ceilroot(M,2):
        raise ValueError("require n >= 10 ceil(sqrt(M))")
    V,E,ports=brick(2,n)
    H={v:[] for v in V}
    Y={scale(14,v):Z0 for v in V}
    demands={};leaf={};spine=[]
    for u,v in E:
        a=0 if u[0]!=v[0] else 1
        color=u[0]%2 if a==0 else 2
        P=padded_wire(color)
        L=[shift(scale(14,u),a,i) for i in range(15)]
        assert L[-1]==scale(14,v)
        H[u].append(color);H[v].append(color)
        for i in range(1,14):
            assert L[i] not in Y
            Y[L[i]]=P[i]
            if 4<=i<=10:
                leaf[L[i]]=shift(L[i],1-a,(-1)**i)
            else:
                demands[L[i]]=2
        spine.extend(zip(L,L[1:]))
    for v in V:
        assert len(set(H[v]))==len(H[v])
        u=scale(14,v)
        if len(H[v])==3:demands[u]=3
        else:leaf[u]=shift(u,1,ports[v])
    assert len(set(leaf.values()))==len(leaf) and not set(leaf.values())&Y.keys()
    assert Y.keys()==demands.keys()|leaf.keys() and not demands.keys()&leaf.keys()
    vector={v:Z0 for v in Y}; dirs={v:[] for v in Y}
    for u,v in spine:
        d=minus(Y[v],Y[u]);assert dot(d,d,D)==1
        vector[u]=plus(vector[u],d);vector[v]=minus(vector[v],d)
        dirs[u].append(d);dirs[v].append(scale(-1,d))
    for v in demands:assert vector[v]==Z0
    for v in leaf:assert dot(vector[v],vector[v],D)==1
    K=2400*ceilroot(M,2);t=Q(1,64*(K+1)**2);s=1/(1-t)
    T={leaf[v]:plus(scale(s,minus(Y[v],vector[v])),(t*Q(i+1,100*(len(leaf)+1)),Q(0)))
       for i,v in enumerate(leaf)}
    assert len(set(T.values()))==len(T) and all(dot(p,p,D)<Q(289,4) for p in T.values())
    G=spine+list(leaf.items()); X=Y.keys()|T.keys()
    up={frozenset((u,shift(u,a,1))) for u in X for a in (0,1) if shift(u,a,1) in X}
    assert len(up)==len(G) and {frozenset(e) for e in G}==up
    Dg={u:0 for u in X}
    for u,v in G:Dg[u]+=1;Dg[v]+=1
    assert max(Dg.values())<=3
    return dict(Y=Y,base=V,baseedges=E,dirs=dirs,M=M,K=K,t=t,s=s,leaf=leaf,targets=T,
                stress_sum=vector,spine=spine,edges=G,permanent=demands,n=n)


def _projection(P):
    if len(P)==1:
        return scale(P[0][1],P[0][0])
    if len(P)==2 and dot(P[0][0],P[1][0],D)==-1:
        if P[0][1]+P[1][1]!=0:
            raise ValueError("straight two-port junction must have zero net projection")
        return scale(P[0][1],P[0][0])
    return A["junction_projection"](P)


def place(data,retained):
    """Select literal in-grid leaf labels. Return real points and true edge squares."""
    S=set(retained); leaf=data["leaf"]; E=data["spine"]; Y=data["Y"]; des=data["targets"]
    if len(S)>data["M"] or not S<=des.keys():
        raise ValueError("unsupported retained set")
    demands=data["permanent"]|{v:4 for v,w in leaf.items() if w in S}
    F,cut=batch_flow(Y,E,demands,data["K"])
    if F is None:
        raise ValueError(f"capacity failed; exact cut {cut!r}")
    P={v:[] for v in Y}
    for (u,v),f in F.items():
        d=minus(Y[v],Y[u])
        P[u].append((d,Q(1)+f));P[v].append((scale(-1,d),Q(1)-f))
    W={v:_projection(q) for v,q in P.items()}
    t,s=data["t"],data["s"]
    y={v:scale(s,plus(p,scale(t,W[v]))) for v,p in Y.items()}
    y.update({w:des[w] if w in S else y[v] for v,w in leaf.items()})
    l2={(v,w):dot(minus(y[v],y[w]),minus(y[v],y[w]),D) for v,w in data["edges"]}
    assert set(y)==Y.keys()|des.keys() and all(c<1 for c in l2.values())
    return y,l2
