"""A265: sparse contractions and shortest tight paths for Kron leading terms.

Input (n, boundary, edges), vertex labels 0..n-1, edge tuples
(u,v,exponent,positive_coefficient), rational values. Loops are disallowed;
parallel edges are allowed. Output dictionaries key the ordered boundary pair:
None means exactly zero, (a,w) means w*t**a*(1+o(1)) as t -> 0+.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from heapq import heappush,heappop


def _plus(x,y):
    if x is None or y[0] < x[0]:
        return y
    if x[0] < y[0]:
        return x
    return (x[0],x[1]+y[1])


def _put(E,u,v,e):
    k=tuple(sorted((u,v)))
    E[k]=_plus(E.get(k),e)


def _adj(V,E):
    g={i:{} for i in V}
    for (u,v),e in E.items():
        g[u][v]=g[v][u]=e
    return g


def _network(n,boundary,edges):
    if not isinstance(n,int) or n<1:
        raise ValueError("n must be a positive integer")
    V=set(range(n))
    B=set(boundary)
    if not B or not B<=V:
        raise ValueError("invalid boundary")
    E={}
    for u,v,a,w in edges:
        if u not in V or v not in V or u==v:
            raise ValueError("invalid edge")
        a,w=F(a),F(w)
        if w<=0:
            raise ValueError("conductance coefficient must be positive")
        _put(E,u,v,(a,w))
    g=_adj(V,E)
    seen=set(B)
    todo=list(B)
    while todo:
        for v in g[todo.pop()]:
            if v not in seen:
                seen.add(v)
                todo.append(v)
    if seen!=V:
        raise ValueError("every connected component must meet the boundary")
    return V,B,E


@dataclass(frozen=True)
class Contraction:
    vertices: tuple
    threshold: F
    exit_margin: F


@dataclass(frozen=True)
class Answer:
    terms: dict
    contractions: tuple
    final_size: int


def _minimum(g,B):
    return {v:min(a for a,w in row.values()) for v,row in g.items() if v not in B}


def _clusters(g,B,mu):
    unseen=set(g)-B
    out=[]
    # Symmetry makes strongly connected zero arcs exactly these equal-minimum
    # undirected components. A zero arc to the outside makes a component open.
    while unseen:
        w=min(unseen)
        unseen.remove(w)
        C={w}
        todo=[w]
        while todo:
            u=todo.pop()
            for v,e in g[u].items():
                if v in unseen and e[0]==mu[u]==mu[v]:
                    unseen.remove(v)
                    todo.append(v)
                    C.add(v)
        exits=[a for u in C for v,(a,w) in g[u].items() if v not in C]
        if exits and min(exits)>mu[w]:
            assert len(C)>1
            out.append((C,mu[w],min(exits)-mu[w]))
    return out


def _contract(V,E,labels,C0):
    root={v:v for v in V}
    for C,mu,gap in C0:
        r=min(C)
        L=()
        for v in C:
            root[v]=r
            L+=labels.pop(v)
        labels[r]=tuple(sorted(L))
    Q={}
    for (u,v),e in E.items():
        a,b=root[u],root[v]
        if a!=b:
            _put(Q,a,b,e)
    return set(root.values()),Q


def _solve(A,b):
    W=[list(row)+[v] for row,v in zip(A,b)]
    n=len(W)
    for j in range(n):
        q=next((k for k in range(j,n) if W[k][j]),None)
        if q is None:
            raise ArithmeticError("singular tight block")
        W[j],W[q]=W[q],W[j]
        x=W[j][j]
        W[j]=[a/x for a in W[j]]
        for k in range(n):
            if j!=k and W[k][j]:
                x=W[k][j]
                W[k]=[a-x*b for a,b in zip(W[k],W[j])]
    return [w[-1] for w in W]


def _one_target(g,B,mu,j):
    rev={v:[] for v in g}
    for v,a0 in mu.items():
        for u,(a,w) in g[v].items():
            if u not in B or u==j:
                rev[u].append((v,a-a0))
    d={j:F(0)}
    work=[(F(0),j)]
    while work:
        distance,u=heappop(work)
        if d[u]!=distance:
            continue
        for v,a in rev[u]:
            nxt=distance+a
            if v not in d or nxt<d[v]:
                d[v]=nxt
                heappush(work,(nxt,v))
    vs=sorted(set(d)-B)
    where={v:i for i,v in enumerate(vs)}
    M=[[F(i==k) for k in range(len(vs))] for i in range(len(vs))]
    b=[F(0)]*len(vs)
    for v in vs:
        row=where[v]
        deg=sum(w for a,w in g[v].values() if a==mu[v])
        for u,(a,w) in g[v].items():
            if u in d and a-mu[v]+d[u]==d[v]:
                if u==j:
                    b[row]+=w/deg
                elif u in where:
                    M[row][where[u]]-=w/deg
    conf=dict(zip(vs,_solve(M,b)))
    assert all(v>0 for v in conf.values())
    out={}
    for i in B-{j}:
        leading=g[i].get(j)
        for v,(a,w) in g[i].items():
            if v in conf:
                leading=_plus(leading,(a+d[v],w*conf[v]))
        out[i]=leading
    return out


def leading_response(n,boundary,edges):
    """Sparse topology reductions, Dijkstra, and rational tight equations."""
    V,B,E=_network(n,boundary,edges)
    labels={v:(v,) for v in V}
    trace=[]
    while True:
        g=_adj(V,E)
        mu=_minimum(g,B)
        C0=_clusters(g,B,mu)
        if not C0:
            break
        for C,a,r in C0:
            ids=tuple(sorted(u for v in C for u in labels[v]))
            trace.append(Contraction(ids,a,r))
        V,E=_contract(V,E,labels,C0)
    result={}
    for j in sorted(B):
        for i,v in _one_target(g,B,mu,j).items():
            key=tuple(sorted((i,j)))
            if key in result:
                assert result[key]==v
            else:
                result[key]=v
    return Answer(result,tuple(trace),len(V))


def leading_by_star_mesh(n,boundary,edges):
    """Reference positive star-mesh leading arithmetic (may fill densely)."""
    V,B,E=_network(n,boundary,edges)
    g=_adj(V,E)
    for x in sorted(V-B):
        neighbours=sorted(g[x])
        deg=None
        for u in neighbours:
            deg=_plus(deg,g[x][u])
        for p,u in enumerate(neighbours):
            a,c=g[x][u]
            for v in neighbours[p+1:]:
                b,d=g[x][v]
                e=(a+b-deg[0],c*d/deg[1])
                g[u][v]=g[v][u]=_plus(g[u].get(v),e)
        for u in neighbours:
            del g[u][x]
        del g[x]
    bs=sorted(B)
    return {(i,j):g[i].get(j) for p,i in enumerate(bs) for j in bs[p+1:]}
