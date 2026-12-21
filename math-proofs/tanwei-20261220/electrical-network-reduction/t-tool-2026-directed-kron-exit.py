"""A266: directed Kron leading terms via relative first-exit aggregation.

Input n, boundary, arcs (tail,head,rational exponent,positive coefficient).
Every interior node must have a directed path to some boundary. No self arcs
(self arcs do not affect the row Laplacian). Keys are ordered pairs.
The undirected star-mesh from A265 is NOT used as a directed shortcut.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from heapq import heappush,heappop


def _add(x,y):
    if x is None or x[0]>y[0]:
        return y
    if x[0]<y[0]:
        return x
    return x[0],x[1]+y[1]


def _net(n,boundary,arcs):
    if not isinstance(n,int) or n<1:
        raise ValueError("n must be a positive integer")
    B=set(boundary)
    V=set(range(n))
    if not B or not B<=V:
        raise ValueError("invalid boundary")
    g={v:{} for v in V}
    rev={v:[] for v in V}
    for u,v,a,w in arcs:
        if u==v or u not in V or v not in V:
            raise ValueError("invalid arc")
        a,w=F(a),F(w)
        if w<=0:
            raise ValueError("coefficient must be positive")
        g[u][v]=_add(g[u].get(v),(a,w))
        rev[v].append(u)
    seen=set(B)
    todo=list(B)
    while todo:
        for v in rev[todo.pop()]:
            if v not in seen:
                todo.append(v)
                seen.add(v)
    if seen!=V:
        raise ValueError("each interior vertex needs a path to the boundary")
    return g,B


def _solve(a,b):
    M=[list(row)+[v] for row,v in zip(a,b)]
    n=len(M)
    for j in range(n):
        k=next((i for i in range(j,n) if M[i][j]),None)
        if k is None:
            raise ArithmeticError("singular system")
        M[k],M[j]=M[j],M[k]
        p=M[j][j]
        M[j]=[v/p for v in M[j]]
        for i in range(n):
            if i!=j and M[i][j]:
                q=M[i][j]
                M[i]=[x-q*y for x,y in zip(M[i],M[j])]
    return [row[-1] for row in M]


def _stationary(P):
    n=len(P)
    A=[[P[i][j]-int(i==j) for i in range(n)] for j in range(n)]
    A[-1]=[F(1)]*n
    pi=_solve(A,[F(0)]*(n-1)+[F(1)])
    if min(pi)<=0:
        raise ValueError("requires a strongly connected reflecting subchain")
    return tuple(pi)


def _minima(g,B):
    return {v:min(a for a,w in g[v].values()) for v in g if v not in B}


def _zero_closed(g,B,mu):
    z={v:tuple(u for u,(a,w) in g[v].items() if a==mu[v]) for v in mu}
    rev={v:[] for v in mu}
    for v,row in z.items():
        for u in row:
            if u in rev:
                rev[u].append(v)
    seen=set()
    order=[]
    for v in sorted(z):
        if v in seen:
            continue
        seen.add(v)
        stack=[(v,iter(z[v]))]
        while stack:
            u,arc=stack[-1]
            for w in arc:
                if w in z and w not in seen:
                    seen.add(w)
                    stack.append((w,iter(z[w])))
                    break
            else:
                stack.pop()
                order.append(u)
    seen.clear()
    for v in reversed(order):
        if v in seen:
            continue
        C={v}
        seen.add(v)
        stack=[v]
        while stack:
            for w in rev[stack.pop()]:
                if w not in seen:
                    seen.add(w)
                    C.add(w)
                    stack.append(w)
        if all(w in C for u in C for w in z[u]):
            assert len(C)>1
            return tuple(sorted(C))
    return ()


@dataclass(frozen=True)
class Aggregation:
    participants: tuple     # groups of original vertices
    reflecting_limit: tuple  # stationary weights in the same order
    escape_exponent: F


@dataclass(frozen=True)
class Result:
    terms: dict
    aggregation: tuple
    final_size: int


def _collapse(g,mu,C,labels):
    S=set(C)
    coeff={v:sum(w for a,w in g[v].values() if a==mu[v]) for v in C}
    Q=[[g[v][u][1]/coeff[v] if u in g[v] and g[v][u][0]==mu[v] else F(0)
        for u in C] for v in C]
    pi=_stationary(Q)
    e={}
    for v,p in zip(C,pi):
        for w,(a,k) in g[v].items():
            if w not in S:
                e[w]=_add(e.get(w),(a-mu[v],p*k/coeff[v]))
    r=C[0]
    new={}
    for v in set(g)-S:
        row={}
        for w,a in g[v].items():
            u=r if w in S else w
            row[u]=_add(row.get(u),a)
        new[v]=row
    new[r]=e
    members=tuple(labels[v] for v in C)
    for v in C:
        del labels[v]
    labels[r]=tuple(sorted(x for group in members for x in group))
    return new,Aggregation(members,pi,min(v[0] for v in e.values()))


def _boundary_column(g,B,mu,j):
    rev={v:[] for v in g}
    for v in mu:
        for u,(a,w) in g[v].items():
            if u not in B or u==j:
                rev[u].append((v,a-mu[v]))
    d={j:F(0)}
    heap=[(F(0),j)]
    while heap:
        d0,u=heappop(heap)
        if d0!=d[u]:
            continue
        for v,r in rev[u]:
            q=d0+r
            if v not in d or q<d[v]:
                d[v]=q
                heappush(heap,(q,v))
    vs=sorted(set(d)-B)
    index={v:i for i,v in enumerate(vs)}
    M=[[F(i==k) for k in range(len(vs))] for i in range(len(vs))]
    rhs=[F(0)]*len(vs)
    for v in vs:
        row=index[v]
        leading=sum(w for a,w in g[v].values() if a==mu[v])
        for u,(a,w) in g[v].items():
            if u in d and a-mu[v]+d[u]==d[v]:
                if u==j:
                    rhs[row]+=w/leading
                else:
                    M[row][index[u]]-=w/leading
    coeff=dict(zip(vs,_solve(M,rhs)))
    assert all(w>0 for w in coeff.values())
    ans={}
    for i in B-{j}:
        f=g[i].get(j)
        for v,(a,w) in g[i].items():
            if v in coeff:
                f=_add(f,(a+d[v],w*coeff[v]))
        ans[i,j]=f
    return ans


def directed_leading_response(n,boundary,arcs):
    g,B=_net(n,boundary,arcs)
    agg=[]
    labels={v:(v,) for v in g}
    while True:
        mu=_minima(g,B)
        C=_zero_closed(g,B,mu)
        if not C:
            break
        g,record=_collapse(g,mu,C,labels)
        agg.append(record)
    terms={}
    for j in sorted(B):
        terms.update(_boundary_column(g,B,mu,j))
    return Result(terms,tuple(agg),len(g))


def directed_star_mesh(n,boundary,arcs):
    """Independent positive directed Schur reference, may create fill."""
    g,B=_net(n,boundary,arcs)
    for x in sorted(set(g)-B):
        degree=None
        for v in g[x].values():
            degree=_add(degree,v)
        for u in g:
            if u!=x and x in g[u]:
                a,w=g[u].pop(x)
                for v,(b,z) in g[x].items():
                    if v!=u:
                        q=(a+b-degree[0],w*z/degree[1])
                        g[u][v]=_add(g[u].get(v),q)
        del g[x]
    return {(i,j):g[i].get(j) for i in B for j in B if i!=j}


def reflecting_exit(internal,outside):
    """For a rational row-split killed chain return (pi, reference, exact rows).

    'reference' is the reflecting-stationary exit composition. Every exact
    first-exit row is compared entrywise, even for far rarer exits.
    """
    P=tuple(tuple(map(F,row)) for row in internal)
    R=tuple(tuple(map(F,row)) for row in outside)
    n=len(P)
    if (not n or len(R)!=n or any(len(row)!=n for row in P)
            or not R[0] or any(len(row)!=len(R[0]) for row in R)):
        raise ValueError("invalid split")
    if any(min(a+b)<0 or sum(a+b)!=1 for a,b in zip(P,R)):
        raise ValueError("invalid row probabilities")
    s=tuple(sum(row) for row in R)
    Q=[[P[i][j]+(s[i] if i==j else 0) for j in range(n)] for i in range(n)]
    pi=_stationary(Q)
    avg=sum(p*v for p,v in zip(pi,s))
    if avg<=0:
        raise ValueError("requires an exit")
    nr=len(R[0])
    k=tuple(sum(pi[i]*R[i][j] for i in range(n))/avg for j in range(nr))
    A=[[F(i==j)-P[i][j] for j in range(n)] for i in range(n)]
    rows=tuple(zip(*(_solve(A,[r[j] for r in R]) for j in range(nr))))
    return pi,k,rows
