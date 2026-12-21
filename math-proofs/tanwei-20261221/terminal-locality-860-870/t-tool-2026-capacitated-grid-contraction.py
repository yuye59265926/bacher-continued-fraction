"""Unit induced-grid terminal-testing lower certificates; Python standard library.

sink_flow and prescribed_projections can also be used independently.
A symbolic retained target is (a,b,m,h), meaning (a + b/sqrt(m), h).
The first 2*k coordinates have rational diagonal metric (1,3,...,1,3);
the final distinct-target coordinate is Euclidean. No rounded roots are used.
"""
from collections import deque
from fractions import Fraction as Q
from itertools import product


def sink_flow(vertices, edges, demand, limit):
    """Undirected capacities; free sources at all non-demand vertices.
    Return (oriented edge net flows, feasible, blocking demand subset).
    Vertices hashable, simple edges, nonnegative integer limit and demands.
    """
    V=set(vertices); demand=dict(demand); E=list(edges)
    if (type(limit) is not int or limit<0 or not set(demand)<=V
        or any(type(d) is not int or d<1 for d in demand.values())):
        raise ValueError("invalid capacities or demand vertices")
    if (any(u==v or u not in V or v not in V for u,v in E)
        or len({frozenset(e) for e in E})!=len(E)):
        raise ValueError("edges must be simple")
    source,sink=object(),object()
    res={v:{} for v in V|{source,sink}}
    def add(u,v,c):
        res[u][v]=res[u].get(v,0)+c
        res[v].setdefault(u,0)
    for u,v in E:
        add(u,v,limit);add(v,u,limit)
    quota=sum(demand.values())
    for v in V-set(demand):
        add(source,v,quota)
    for v,d in demand.items():
        add(v,sink,d)
    sent=0; blockers=set()
    while sent<quota:
        prv={source:None}; q=deque([source])
        while q and sink not in prv:
            u=q.popleft()
            for v,c in res[u].items():
                if c>0 and v not in prv:
                    prv[v]=u;q.append(v)
        if sink not in prv:
            blockers=set(demand)-prv.keys()
            # Not all prescribed demands can be supplied across this cut.
            assert sum(demand[v] for v in blockers)>limit*sum(
                (u in blockers)!=(v in blockers) for u,v in E)
            break
        c=quota-sent; v=sink
        while v is not source:
            u=prv[v];c=min(c,res[u][v]);v=u
        v=sink
        while v is not source:
            u=prv[v];res[u][v]-=c;res[v][u]+=c;v=u
        sent+=c
    F={(u,v):limit-res[u][v] for u,v in E}
    div={v:0 for v in V}
    for (u,v),f in F.items():
        assert abs(f)<=limit
        div[u]+=f;div[v]-=f
    if sent==quota:
        assert all(div[v]==-d for v,d in demand.items())
        assert all(div[v]>=0 for v in V-set(demand))
    return F,sent==quota,blockers


def dot(a,b,diag):
    return sum(d*x*y for d,x,y in zip(diag,a,b,strict=True))


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def minus(a,b):
    return tuple(x-y for x,y in zip(a,b,strict=True))


def scale(a,v):
    return tuple(a*x for x in v)


def prescribed_projections(pairs,diag):
    """Minimum-norm vector realizing e_j dot z = q_j in rational coordinates.
    Requires independent e_j; fail on a singular Gram matrix.
    """
    P=[(tuple(map(Q,e)),Q(q)) for e,q in pairs];d=tuple(map(Q,diag))
    if not d or min(d)<=0:
        raise ValueError("nonpositive metric")
    basis=[e for e,q in P];n=len(P)
    G=[[dot(e,f,d) for f in basis]+[q] for e,q in P]
    for i in range(n):
        j=next((j for j in range(i,n) if G[j][i]),None)
        if j is None:
            raise ValueError("dependent directions")
        G[i],G[j]=G[j],G[i]
        c=G[i][i];G[i]=[x/c for x in G[i]]
        for j in range(n):
            if j!=i and G[j][i]:
                c=G[j][i];G[j]=[x-c*y for x,y in zip(G[j],G[i],strict=True)]
    z=tuple(sum(G[i][-1]*basis[i][j] for i in range(n)) for j in range(len(d)))
    assert all(dot(e,z,d)==q for e,q in P)
    return z


def root_ceil(v,k):
    if type(v) is not int or v<1 or k<1:
        raise ValueError("positive integer required")
    a,b=0,v
    while b-a>1:
        m=(a+b)//2
        if m**k>=v:b=m
        else:a=m
    return b


def shift(v,a,t):
    return v[:a]+(v[a]+t,)+v[a+1:]


def brick(k,n):
    """One parity matching on axis 1 (zero based), all other axes retained."""
    if k<2 or n<2:
        raise ValueError("k and n must be at least 2")
    V=list(product(range(n),repeat=k))
    E=[]; ports={v:{-1,1} for v in V}
    for v in V:
        for a in range(k):
            if v[a]+1>=n or (a==1 and (v[0]+v[1])%2):
                continue
            u=shift(v,a,1);E.append((v,u))
            if a==1:
                ports[v].remove(1);ports[u].remove(-1)
    return V,E,{v:min(p) for v,p in ports.items()}


def grid_family(k,n,M):
    """Return domain induced vertices/edges and complete symbolic targets."""
    if M<1 or M>(n//2)**k:
        raise ValueError("need 1 <= M <= floor(n/2)**k")
    V,E,ports=brick(k,n)
    d=(1,3)*k
    cap=20*k*root_ceil(M,k)
    t=Q(1,256*k*(cap+1)**2)
    s=1/(1-t/8)
    U=((Q(1),Q(0)),(Q(-1,2),Q(1,2)),(Q(-1,2),Q(-1,2)))
    p=[(Q(0),Q(0))]
    for i in range(n-1):
        p.append(plus(p[-1],scale((-1)**i,U[i%3])))
    x={v:scale(4,sum((p[j] for j in v),())) for v in V}
    cen={v:scale(4,v) for v in V}
    leaf={v:shift(cen[v],1,ports[v]) for v in V}
    chain={(u,v):[tuple((4-j)*a+j*b for a,b in zip(u,v,strict=True))
                  for j in range(5)] for u,v in E}
    G=[(j,h) for c in chain.values() for j,h in zip(c,c[1:])]
    G += [(cen[v],leaf[v]) for v in V]
    out={v:(Q(0),)*(2*k) for v in V}
    direction={}
    for u,v in E:
        a=scale(Q(1,4),minus(x[v],x[u]))
        assert dot(a,a,d)==1
        direction[u,v]=a
        out[u]=plus(out[u],a);out[v]=minus(out[v],a)
    targets={}
    for i,v in enumerate(V):
        m=dot(out[v],out[v],d)
        assert 1<=m<=k and m.denominator==1
        targets[leaf[v]]=(scale(s,x[v]),scale(-s,out[v]),int(m),
                          Q(i+1,100*(len(V)+1))*t)
    vertices={p for e in G for p in e}
    expect={frozenset((v,shift(v,a,1))) for v in vertices for a in range(k)
            if shift(v,a,1) in vertices}
    got={frozenset(e) for e in G}
    assert len(G)==len(got) and expect==got
    assert len(leaf)==len(set(leaf.values()))
    return dict(V=V,E=E,d=d,capacity=cap,t=t,s=s,x=x,center=cen,leaf=leaf,
                chain=chain,edges=G,vertices=vertices,dir=direction,load=out,
                targets=targets,M=M,k=k,n=n)


def sparse_layout(data, retained):
    """Build a full unit-edge layout respecting arbitrary selected macro labels.
    Returns (rational nonterminal point with final coordinate 0 OR symbolic
    retained point, upper bounds for every exact real squared edge length).
    """
    V=data["V"];E=data["E"];d=data["d"]; k=data["k"]
    S=set(retained)
    if len(S)>data["M"] or not S<=set(V):
        raise ValueError("retained labels outside guarantee")
    F,ok,_=sink_flow(V,E,{v:2*k for v in S},data["capacity"])
    if not ok:
        raise ArithmeticError("known isoperimetric cut bound violated")
    P={v:[] for v in V}
    for (u,v),f in F.items():
        a=data["dir"][u,v]
        P[u].append((a,Q(1,2)+f))
        P[v].append((scale(-1,a),Q(1,2)-f))
    z={v:prescribed_projections(P[v],d) for v in V}
    assert all(dot(a,a,d)<=4*k*(data["capacity"]+1)**2 for a in z.values())
    x=data["x"];t=data["t"];s=data["s"];out=data["load"]
    pos={data["center"][v]:plus(x[v],scale(t,z[v])) for v in V}
    X={};B={}
    for (u,v),c in data["chain"].items():
        for i,p in enumerate(c):
            X[p]=scale(s,plus(scale(Q(4-i,4),pos[c[0]]),scale(Q(i,4),pos[c[4]])))+(Q(0),)
            if i:
                D=minus(X[p][:-1],X[c[i-1]][:-1])
                B[c[i-1],p]=dot(D,D,d)
    for v,l in data["leaf"].items():
        u=data["center"][v]
        if v not in S:
            X[l]=X[u]
            B[u,l]=Q(0)
        else:
            a,b,m,h=data["targets"][l]
            assert dot(out[v],z[v],d)<=-k
            assert dot(out[v],z[v],d)**2 >= m
            X[l]=(a,b,m,h)
            B[u,l]=s*s*(1-2*t+t*t*dot(z[v],z[v],d))+h*h
    assert len(B)==len(data["edges"]) and set(X)==data["vertices"]
    assert all(l<1 for l in B.values())
    return X,B
