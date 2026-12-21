"""Weighted-cut to geometric obstruction and finite sparse-cover witnesses.
Exact rational arithmetic, standard library only. Graph edges carry routing
conductance, but every edge of the resulting geometry has nominal budget one.
A leaf coordinate (a,b,m,h) denotes (a+b/sqrt(m), h), with simplex chart
inner product sum_i x_i y_i / 2. A certified lower h on small cuts is a
precondition, unless measure_cut_bound is called to verify it exhaustively.
"""
from fractions import Fraction as Q
from collections import deque
from itertools import combinations


def _graph(vertices,edges):
    V=list(vertices);E=list(edges);A={v:set() for v in V}
    if len(A)!=len(V):raise ValueError("repeated vertex")
    for u,v in E:
        if u not in A or v not in A or u==v or v in A[u]:
            raise ValueError("non-simple edge list")
        A[u].add(v);A[v].add(u)
    return V,E,A


def measure_cut_bound(vertices,edges,mu,M):
    """Exhaustive minimum mu(vertex-boundary)/mu(U) for |U|<=M."""
    V,E,A=_graph(vertices,edges)
    mu={v:Q(mu[v]) for v in V}
    if not (1<=M<len(V)) or min(mu.values())<=0:raise ValueError("bad support/threshold")
    alpha=None; witness=None
    for j in range(1,M+1):
        for U0 in combinations(V,j):
            U=set(U0)
            out=set().union(*(A[u] for u in U))-U
            a=sum(mu[v] for v in out)/sum(mu[v] for v in U)
            if alpha is None or a<alpha:alpha,witness=a,U
    return alpha,witness


def weighted_flow(vertices,capacities,demands):
    """Undirected rational net flow with free supply outside demand support.
    If infeasible, return a strict blocking subset of demand vertices.
    """
    V=list(vertices); C={e:Q(v) for e,v in capacities.items()}
    V,E,_=_graph(V,C)
    D={v:Q(x) for v,x in demands.items()}
    if not D.keys()<=set(V) or any(x<=0 for x in D.values()) or any(x<0 for x in C.values()):
        raise ValueError("invalid demand/capacity")
    S,T=object(),object();quota=sum(D.values(),Q(0))
    R={u:{} for u in set(V)|{S,T}}
    def edge(u,v,c):
        R[u][v]=R[u].get(v,Q(0))+c;R[v].setdefault(u,Q(0))
    for (u,v),c in C.items():
        edge(u,v,c);edge(v,u,c)
    for v in V:
        if v in D:edge(v,T,D[v])
        else:edge(S,v,quota)
    val=Q(0)
    while val<quota:
        parent={S:None};q=deque([S])
        while q and T not in parent:
            u=q.popleft()
            for v,c in R[u].items():
                if c>0 and v not in parent:parent[v]=u;q.append(v)
        if T not in parent:
            U=D.keys()-parent.keys()
            assert sum(D[u] for u in U)>sum(c for (u,v),c in C.items() if (u in U)!=(v in U))
            return None,U
        d=quota-val;v=T
        while v is not S:
            u=parent[v];d=min(d,R[u][v]);v=u
        v=T
        while v is not S:
            u=parent[v];R[u][v]-=d;R[v][u]+=d;v=u
        val+=d
    F={(u,v):c-R[u][v] for (u,v),c in C.items()}
    bal={v:Q(0) for v in V}
    for (u,v),f in F.items():
        assert abs(f)<=C[u,v]
        bal[u]+=f;bal[v]-=f
    assert all(bal[v]==-d for v,d in D.items())
    return F,None


def dot(x,y):
    return Q(sum(a*b for a,b in zip(x,y,strict=True)))/2

def scale(t,x):return tuple(t*a for a in x)

def plus(x,y):return tuple(a+b for a,b in zip(x,y,strict=True))

def minus(x,y):return plus(x,scale(-1,y))


def square_colors(V,A):
    C={}
    for u in V:
        used={C[v] for v in A[u]|{w for v in A[u] for w in A[v]} if v in C}
        c=0
        while c in used:c+=1
        C[u]=c
    return C


def build(vertices,edges,mass,M,alpha,color=None,exhaustive=False):
    """Hypothesis: all |U|<=M have mu(partial U)>=alpha*mu(U).
    Exhaustive=True checks this hypothesis on a small host before using it.
    """
    V,E,A=_graph(vertices,edges);alpha=Q(alpha)
    if not(1<=M<len(V)) or alpha<=0 or any(not A[v] for v in V):
        raise ValueError("bad threshold, expansion, or isolated vertex")
    mu={v:Q(mass[v]) for v in V}
    if min(mu.values())<=0:raise ValueError("support contains nonpositive mass")
    if exhaustive and measure_cut_bound(V,E,mu,M)[0]<alpha:
        raise ValueError("asserted vertex expansion does not hold")
    Delta=max(len(x) for x in A.values())
    kappa=alpha/(2*Delta+alpha)
    K=-(-Q(2,1)//kappa)
    c={(u,v):mu[u]+mu[v] for u,v in E}
    m={v:sum(mu[v]+mu[w] for w in A[v]) for v in V}
    C=square_colors(V,A) if color is None else dict(color)
    if set(C)!=set(V) or any(len({C[v]}|{C[w] for w in A[v]})!=1+len(A[v]) for v in V):
        raise ValueError("not a square coloring")
    cols=list(dict.fromkeys(C.values()));q=len(cols)
    X={v:tuple(Q(int(j==C[v])) for j in cols) for v in V}
    B={v:tuple(sum((mu[v]+mu[w])*(X[w][i]-X[v][i]) for w in A[v])
               for i in range(q)) for v in V}
    t=Q(1,64*Delta*(K+1)**2);s=1/(1-t/2)
    L={}
    for i,v in enumerate(V):
        z=dot(B[v],B[v])
        assert 0<z<=m[v]**2
        L[v]=(scale(s,X[v]),scale(-s,B[v]),z,Q(i+1,100*(len(V)+1))*t)
    assert len(set(L.values()))==len(L)
    return dict(V=V,E=E,A=A,c=c,m=m,mu=mu,B=B,X=X,targets=L,kappa=kappa,K=K,
                t=t,s=s,Delta=Delta,M=M,ambient=q-1)


def place(d,selected):
    """Exact hub positions, symbolic attached-leaf positions, upper norm²."""
    V=d["V"];E=d["E"];X=d["X"];B=d["B"];L=d["targets"]
    S=set(selected);Z0=(Q(0),)*len(next(iter(X.values())))
    if not S<=set(V) or len(S)>d["M"]:raise ValueError("outside subset range")
    K=d["K"]
    F,U=weighted_flow(V,{e:K*c for e,c in d["c"].items()},{v:2*d["m"][v] for v in S})
    if F is None:raise ValueError(f"routing failed at true cut {U!r}")
    P={v:[] for v in V};t=d["t"];s=d["s"]
    for (u,v),f in F.items():
        e=minus(X[v],X[u]);q=f/d["c"][u,v]
        P[u].append((e,Q(1,2)+q));P[v].append((scale(-1,e),Q(1,2)-q))
    Z={}
    for v,Qv in P.items():
        # Gram=(I+J)/2, inverse=2(I-J/(d+1)).
        mean=sum(q for e,q in Qv)/(len(Qv)+1)
        z=Z0
        for e,q in Qv:z=plus(z,scale(2*(q-mean),e))
        assert all(dot(z,e)==q for e,q in Qv)
        Z[v]=z
    Y={v:scale(s,plus(X[v],scale(t,Z[v])))+(Q(0),) for v in V}
    leaves={v:L[v] if v in S else Y[v] for v in V}
    edge2={(u,v):dot(minus(Y[u][:-1],Y[v][:-1]),minus(Y[u][:-1],Y[v][:-1]))
           for u,v in E}
    leaf2={}
    for v in V:
        if v in S:
            z=dot(B[v],Z[v])
            assert z<=-3*d["m"][v]/2 and 4*z*z>=9*L[v][2]
            leaf2[v]=s*s*(1-3*t+t*t*dot(Z[v],Z[v]))+L[v][3]**2
        else:leaf2[v]=Q(0)
    assert all(x<1 for x in edge2.values()) and all(x<1 for x in leaf2.values())
    return Y,leaves,edge2,leaf2


def kernels_from_sparse(vertices,dist,R,S,weighted_partitions):
    """Finite probability distribution over separated families -> A kernels.
    Partition families may leave vertices uncovered; this is charged explicitly.
    """
    V=list(vertices);Vs=set(V);out={v:{} for v in V};p0={v:Q(0) for v in V}
    total=Q(0)
    for weight,layout in weighted_partitions:
        w=Q(weight);total+=w
        if w<0:raise ValueError("weights must be nonnegative")
        prev=set()
        for P0 in layout:
            P=set(P0)
            if not P or not P<=Vs or P&prev or any(dist(u,v)<=R for u in P for v in prev):
                raise ValueError("non-separated or malformed family")
            if any(dist(u,v)>S for u in P for v in P):raise ValueError("diameter bound")
            lead=next(v for v in V if v in P)
            for v in P:
                out[v][lead]=out[v].get(lead,Q(0))+w
                p0[v]+=w
            prev|=P
        for v in Vs-prev:out[v][v]=out[v].get(v,Q(0))+w
    if total!=1:raise ValueError("not a probability distribution")
    gap=1-min(p0.values(),default=Q(1))
    l1=max((sum(abs(out[u].get(w,0)-out[v].get(w,0)) for w in out[u].keys()|out[v].keys())
            for u in V for v in V if dist(u,v)<=R),default=Q(0))
    assert l1<=4*gap
    return out,gap,l1
