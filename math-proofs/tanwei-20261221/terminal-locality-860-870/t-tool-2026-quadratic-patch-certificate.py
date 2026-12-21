"""Exact rational quadratic patch certificates for pinned Hilbert graph layouts.
A graph edge is (u,v,nominal_cap_squared,conductance).
Coordinates use a positive rational diagonal inner product.
Python 3.10+, standard library; no numerical tolerance or graph package.
"""
from fractions import Fraction as Q


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def norm2(x,d):
    return sum(a*t*t for a,t in zip(d,x,strict=True))


def _coordinates(x,d):
    z=tuple(map(Q,x))
    if len(z)!=len(d):
        raise ValueError("coordinate dimension")
    return z


def gauss(A,B):
    """Exact nonsingular linear system; B may have multiple columns."""
    n=len(A)
    if n==0:
        return []
    W=[list(map(Q,a))+list(map(Q,b)) for a,b in zip(A,B,strict=True)]
    for j in range(n):
        k=next((i for i in range(j,n) if W[i][j]),None)
        if k is None:
            raise ArithmeticError("singular anchored Dirichlet block")
        W[j],W[k]=W[k],W[j]
        z=W[j][j]
        W[j]=[u/z for u in W[j]]
        for i in range(n):
            if i!=j and W[i][j]:
                z=W[i][j]
                W[i]=[u-z*v for u,v in zip(W[i],W[j],strict=True)]
    return [tuple(w[n:]) for w in W]


def dirichlet(vertices, edges, pins, diag):
    """Minimize sum_{u-v} w||y_v-y_u||^2 with these pins, exactly.
    Edges here are triples (u,v,w); zero-weight edges do not couple components.
    Returns (minimum,y), with harmonicity audited on all unpinned vertices.
    """
    V=set(vertices); pins=dict(pins)
    if not set(pins)<=V:
        raise ValueError("pin outside slice")
    diag=tuple(map(Q,diag))
    if not diag or min(diag)<=0:
        raise ValueError("nonpositive metric")
    pins={v:_coordinates(p,diag) for v,p in pins.items()}
    E=[(u,v,Q(c)) for u,v,c in edges]
    adj={v:{} for v in V}
    for u,v,c in E:
        if c<0 or u==v or u not in V or v not in V:
            raise ValueError("invalid local edge")
        if c:
            adj[u][v]=adj[u].get(v,Q(0))+c
            adj[v][u]=adj[v].get(u,Q(0))+c
    y=dict(pins); waiting=set(V); zero=(Q(0),)*len(diag)
    while waiting:
        r=waiting.pop(); component=[r]
        for u in component:
            for v in adj[u]:
                if v in waiting:
                    component.append(v)
                    waiting.remove(v)
        if not set(component).intersection(pins):
            y.update({v:zero for v in component})
            continue
        F=[u for u in component if u not in pins]
        J={u:i for i,u in enumerate(F)}
        K=[[Q(0)]*len(F) for _ in F]
        B=[[Q(0)]*len(diag) for _ in F]
        for i,u in enumerate(F):
            for v,c in adj[u].items():
                K[i][i]+=c
                if v in J:
                    K[i][J[v]]-=c
                else:
                    for k,p in enumerate(pins[v]):
                        B[i][k]+=c*p
        y.update(zip(F,gauss(K,B),strict=True))
    for u in V-set(pins):
        if any(sum(c*(y[u][j]-y[v][j]) for v,c in adj[u].items())
               for j in range(len(diag))):
            raise ArithmeticError("harmonicity failure")
    return sum(c*norm2(sub(y[u],y[v]),diag) for u,v,c in E), y


def band_weights(heights,L):
    """Common rational 2-overlap partition. heights are a vertex -> depth map."""
    L=Q(L)
    if L<=0:
        raise ValueError("positive L required")
    ans={}
    for u,h in heights.items():
        j=Q(h)//L;t=Q(h)/L-j
        a=(1-t*t)/(1+t*t);b=2*t/(1+t*t)
        ans[u]={k:w for k,w in ((j-1,a),(j,b)) if w}
    return ans


def tensor_bands(points,L):
    """Finite Cartesian product of the rational weights."""
    if not points:
        return {}
    m=len(next(iter(points.values())))
    if any(len(x)!=m for x in points.values()):
        raise ValueError("unequal domain coordinate dimensions")
    ans={u:{():Q(1)} for u in points}
    for i in range(m):
        A=band_weights({u:p[i] for u,p in points.items()},L)
        ans={u:{k+(j,):v*w for k,v in row.items() for j,w in A[u].items()}
             for u,row in ans.items()}
    return ans


def harvest(edges,pins,diag,weights,layout,lam2):
    """Audit a full active harmonic certificate and extract quadratic patch
    lower bounds. The caller supplies an optimum candidate, not merely pins.

    weights[u] is {patch: nonnegative chi}; rows have square norm exactly 1.
    A patch certificate uses only edges whose two endpoint weights are positive.
    A positive ratio excess proves local infeasibility; failed extraction does not.
    """
    V=set(weights); d=tuple(map(Q,diag)); lam2=Q(lam2)
    if not V or set(layout)!=V or not set(pins)<=V or not pins or lam2<=0:
        raise ValueError("invalid graph, pins or lambda")
    if not d or min(d)<=0:
        raise ValueError("invalid inner product")
    y={u:_coordinates(p,d) for u,p in layout.items()}
    P={u:_coordinates(p,d) for u,p in pins.items()}
    if any(y[u]!=p for u,p in P.items()):
        raise ValueError("layout changed a pin")
    D2=max(norm2(sub(p,q),d) for p in P.values() for q in P.values())
    chi={u:{k:Q(a) for k,a in row.items() if a} for u,row in weights.items()}
    if any(any(a<0 for a in row.values()) or sum(a*a for a in row.values())!=1
           for row in chi.values()):
        raise ValueError("not a nonnegative square partition")
    C={}; S={}; T={}; H={u:[Q(0)]*len(d) for u in V}
    for u,row in chi.items():
        for k in row:
            S.setdefault(k,set()).add(u)
            C.setdefault(k,[])
            T.setdefault(k,Q(0))
    variance=Q(0); W=Q(0); gamma2=Q(0)
    for u,v,ell2,c in edges:
        ell2,c=Q(ell2),Q(c)
        if u==v or u not in V or v not in V or ell2<=0 or c<0:
            raise ValueError("invalid edge")
        diff=sub(y[v],y[u]); z=norm2(diff,d)
        if z>lam2*ell2 or (c and z!=lam2*ell2):
            raise ValueError("edge not active/aligned at supplied cap")
        g=sum((chi[u].get(k,0)-chi[v].get(k,0))**2
              for k in chi[u].keys()|chi[v].keys())
        gamma2=max(gamma2,g/ell2)
        if c:
            variance+=c*g; W+=c*ell2
            for j,q in enumerate(diff):
                H[u][j]-=c*q;H[v][j]+=c*q
            for k in chi[u].keys() & chi[v].keys():
                a=c*(chi[u][k]**2+chi[v][k]**2)/2
                C[k].append((u,v,a));T[k]+=a*ell2
    if not W or any(any(H[u]) for u in V-set(P)):
        raise ValueError("no nonzero globally harmonic active certificate")
    out={}
    for k,Vk in S.items():
        if T[k]:
            Qk={u:P[u] for u in Vk & P.keys()}
            ek,x=dirichlet(Vk,C[k],Qk,d)
            out[k]={"nominal":T[k],"energy":ek,"ratio":ek/T[k],"edges":C[k],
                    "pins":Qk,"potential":x}
    r=max((a["ratio"] for a in out.values()),default=Q(0))
    error=Q(13,2)*D2*variance/W
    if lam2>r+error:
        raise ArithmeticError("quadratic localization inequality fails")
    return {"patches":out,"best":max(out,key=lambda k:out[k]["ratio"],default=None),
            "lambda2":lam2,"diameter2":D2,"nominal":W,"partition_energy":variance,
            "error":error,"max_gradient2":gamma2,"max_ratio":r}
