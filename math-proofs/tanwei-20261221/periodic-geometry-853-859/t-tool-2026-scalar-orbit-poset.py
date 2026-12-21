"""A376: exact scalar periodic release via a finite orbit poset.

For each phase, input rows of (label_offset, nonnegative_keep_weight).
Fractions are used throughout; input values may be rational strings.
No state-space grid and no dependency on earlier tools.
"""
from collections import deque
from fractions import Fraction as F


def _network(weights, arrows):
    n=len(weights); total=sum(weights,F(0))
    cap={(2*n,i):w for i,w in enumerate(weights)}
    cap.update({(n+i,2*n+1):w for i,w in enumerate(weights)})
    cap.update({(i,n+j):total+1 for i,j in arrows})
    return cap,n,total


def verify_cut(weights, arrows, cert):
    """Check a weighted antichain, a flow and a matching cut."""
    weights,arrows=tuple(map(F,weights)),tuple(arrows)
    cap,n,total=_network(weights,arrows)
    s,t=2*n,2*n+1
    keep,cut,flow=cert["keep"],cert["cut"],cert["flow"]
    if s not in cut or t in cut or not cut<=set(range(t+1)):
        return False
    if not keep<=set(range(n)) or keep!={i for i in range(n) if i in cut and n+i not in cut}:
        return False
    if any(i in keep and j in keep for i,j in arrows) or set(flow)!=set(cap):
        return False
    div=[F(0)]*(t+1)
    for (u,v),x in flow.items():
        if not 0<=x<=cap[u,v]:
            return False
        div[u]+=x; div[v]-=x
    low=sum(w for (u,v),w in cap.items() if u in cut and v not in cut)
    score=sum(F(weights[i]) for i in keep)
    return (not any(div[:s]) and div[s]==-div[t]==low==total-score
            and cert["score"]==score)


def antichain(weights, arrows):
    """Maximum weighted antichain of an explicitly transitively closed order."""
    weights=tuple(map(F,weights)); arcs=tuple(dict.fromkeys(arrows)); n=len(weights)
    if any(w<0 for w in weights) or any(i==j or min(i,j)<0 or max(i,j)>=n for i,j in arcs):
        raise ValueError("need nonnegative weights and a strict partial order")
    up=[set() for _ in weights]
    for i,j in arcs:
        up[i].add(j)
    if any(j in up[j] or i in up[j] or not up[j]<=up[i] for i,j in arcs):
        raise ValueError("need transitive closure, not just cover edges")
    cap,n,total=_network(weights,arcs); s,t=2*n,2*n+1
    res=[{} for _ in range(t+1)]
    for (u,v),w in cap.items():
        res[u][v]=w; res[v][u]=F(0)
    def bfs():
        prev={s:s}; st=deque([s])
        while st and t not in prev:
            u=st.popleft()
            for v,w in res[u].items():
                if w>0 and v not in prev:
                    prev[v]=u; st.append(v)
        return prev
    while True:
        prev=bfs()
        if t not in prev:
            break
        edges=[]; v=t
        while v!=s:
            u=prev[v]; edges.append((u,v)); v=u
        x=min(res[u][v] for u,v in edges)
        for u,v in edges:
            res[u][v]-=x; res[v][u]+=x
    keep=frozenset(i for i in range(n) if i in prev and n+i not in prev)
    cert=dict(score=sum((weights[i] for i in keep),F(0)),keep=keep,
              cut=frozenset(prev),flow={e:w-res[e[0]][e[1]] for e,w in cap.items()})
    assert verify_cut(weights,arcs,cert)
    return cert


def endpoints(shift, period):
    """The closest nonnegative and nonpositive representatives."""
    a=shift%period
    return (a,a-period) if a else (0,)


def labels(rows):
    out=tuple((i,F(x),F(w)) for i,row in enumerate(rows) for x,w in row)
    if not rows or any(w<0 for _,_,w in out):
        raise ValueError("invalid period")
    return out


def orbit_thresholds(drift, rows):
    """Map high-offset to low-offset type pair -> candidate radius (> |drift|)."""
    v=F(drift); p=len(rows); a=labels(rows)
    ans={}
    for i,(s,x,_) in enumerate(a):
        for j,(t,y,_) in enumerate(a):
            if x>y:
                cut=max((x-y+v*d)/(2+abs(d)) for d in endpoints(s-t,p))
                if cut>abs(v):
                    ans[i,j]=cut
    return ans


def periodic_release(drift, rows, radius):
    """Exact release weight per step for the unanchored periodic scalar strip.

    For anchored finite strips, the mean is exact only in the infinite-length
    limit at radius > abs(drift). At radius == abs(drift) anchors can change it.
    """
    v,r=F(drift),F(radius)
    if r<abs(v):
        raise ValueError("radius below drift")
    a=labels(rows); p=len(rows)
    arrows=tuple(e for e,x in orbit_thresholds(v,rows).items() if r<x)
    weights=tuple(w for _,_,w in a)
    cert=antichain(weights,arrows)
    keep=cert["keep"]
    z=tuple(min((a[j][1]+r+v*d+r*abs(d)
                 for j in keep for d in endpoints(a[j][0]-s,p)),default=F(0))
            for s in range(p))
    assert all(abs(v+z[(s+1)%p]-z[s])<=r for s in range(p))
    assert all(abs(z[a[j][0]]-a[j][1])<=r for j in keep)
    return dict(mean=(sum(weights)-cert["score"])/p,arrow=arrows,offset=z,
                cert=cert,labels=a)


def staircase(drift, rows):
    """List (start_radius, release_weight_per_step) of actual plateaus."""
    v=F(drift); ans=[]
    for r in sorted({abs(v),*orbit_thresholds(v,rows).values()}):
        f=periodic_release(v,rows,r)["mean"]
        if not ans or f!=ans[-1][1]:
            ans.append((r,f))
    return tuple(ans)


def finite_intervals(entries, distance, lipschitz, required=()):
    """Exact finite scalar interval editing in an arbitrary finite metric.

    entries[i]=(site,low,high,weight); distance must be a genuine metric.
    Return retained labels and concrete values at every site, or None for
    conflicting required labels. The caller supplies the metric, not a graph.
    """
    a=tuple((q,F(l),F(u),F(w)) for q,l,u,w in entries)
    k=F(lipschitz); req=frozenset(required); idx=set(range(len(a)))
    if k<0 or not req<=idx or any(l>u or w<0 for _,l,u,w in a):
        raise ValueError("invalid intervals")
    def before(i,j):
        q,l,_,_=a[i]; q2,_,u,_=a[j]
        return l>u+k*F(distance(q,q2))
    if any(before(i,j) for i in req for j in req):
        return None
    cand=tuple(i for i in sorted(idx-req)
               if not any(before(i,j) or before(j,i) for j in req))
    arrows=tuple((i,j) for i,x in enumerate(cand) for j,y in enumerate(cand) if before(x,y))
    cert=antichain(tuple(a[i][3] for i in cand),arrows)
    keep=req|frozenset(cand[j] for j in cert["keep"])
    value={q:min((a[j][2]+k*F(distance(q,a[j][0])) for j in keep),default=F(0))
           for q,_,_,_ in a}
    assert all(a[j][1]<=value[a[j][0]]<=a[j][2] for j in keep)
    return dict(keep=keep,value=value,score=sum((a[j][3] for j in keep),F(0)),
                optional_index=cand,arrow=arrows,cert=cert)
