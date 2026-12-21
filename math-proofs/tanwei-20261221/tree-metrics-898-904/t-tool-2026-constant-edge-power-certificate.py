"""A426: exact rational edge-interaction brackets for powered tree metrics.

Strict all-vector certificate via positive row scaling, or a sign-resolved
supplied witness. Suppresses unmarked degree-two points and irrelevant tails.
Not a critical-exponent solver. Only standard library.
"""
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(maxsize=10000)
def pow_interval(x,q,bits):
    x,q=Q(x),Q(q)
    if x<0 or q<=0 or bits<1:raise ValueError("bad power input")
    p,r=q.numerator,q.denominator
    s=1<<bits; u=x.numerator**p*s**r; v=x.denominator**p
    k=u//v
    lo,hi=0,1<<((k.bit_length()+r-1)//r)
    while hi-lo>1:
        t=(lo+hi)//2
        if t**r<=k:lo=t
        else:hi=t
    return Q(lo,s),Q(lo if lo**r*v==u else lo+1,s)


def _plus(X,Y):return X[0]+Y[0],X[1]+Y[1]


def _scale(X,a):
    return (a*X[0],a*X[1]) if a>=0 else (a*X[1],a*X[0])


def _cross(a,b,g,q,bits):
    return _plus(_plus(pow_interval(g+a+b,q,bits),pow_interval(g,q,bits)),
                 _scale(_plus(pow_interval(g+a,q,bits),pow_interval(g+b,q,bits)),-1))


def pair_interval(a,b,g,q,bits=44):
    """Coefficient for disjoint interiors of segments of lengths a,b and gap g."""
    a,b,g,q=map(Q,(a,b,g,q))
    if min(a,b)<=0 or g<0 or not 1<q<=2:
        raise ValueError("positive lengths, g>=0, 1<q<=2 required")
    s=min(a,b)
    a,b,g=a/s,b/s,g/s
    A,B=_cross(a,b,g,q,bits)
    d,e=pow_interval(a*b,q/2,bits)
    assert d>=1
    return max(Q(0),A)/(2*e),min(Q(1),B/(2*d))


def skeleton(edges,marks):
    m=tuple(marks); M=set(m)
    if len(M)!=len(m) or len(m)<2:raise ValueError("distinct marks needed")
    G={u:{} for u in m}; nE=0
    for u,v,l in edges:
        l=Q(l)
        if u==v or l<=0:raise ValueError("positive tree edges")
        Gu=G.setdefault(u,{});Gv=G.setdefault(v,{})
        if v in Gu:raise ValueError("duplicate edge")
        Gu[v]=Gv[u]=l;nE+=1
    if nE!=len(G)-1:raise ValueError("not a tree")
    seen={m[0]};todo=[m[0]]
    for u in todo:
        for v in G[u]:
            if v not in seen:seen.add(v);todo.append(v)
    if len(seen)!=len(G):raise ValueError("not connected")
    todo=[u for u in G if u not in M and len(G[u])<=2]
    while todo:
        u=todo.pop()
        if u not in G or u in M or len(G[u])>2: continue
        nbr=tuple(G[u].items())
        for v,w in nbr:del G[v][u]
        if len(nbr)==2:
            (a,l),(b,r)=nbr
            assert b not in G[a]
            G[a][b]=G[b][a]=l+r
        del G[u]
        todo.extend(v for v,w in nbr if v not in M and len(G[v])<=2)
    return G,m


def certificate(edges,marks,q,bits=44,scaling=None,charge=None):
    """Upper row ratio for this shape; optionally exact-interval witness."""
    q=Q(q)
    if not 1<q<=2:raise ValueError("need 1<q<=2")
    G,M=skeleton(edges,marks);root=M[0]
    if charge is not None:
        z={u:Q(charge.get(u,0)) for u in M}
        if any(u not in M for u in charge) or sum(z.values()) or not any(z.values()):
            raise ValueError("nonzero zero-sum charge on marks required")
    else:z=None
    par={root:None}; paths={};order=[];todo=[root]
    while todo:
        u=todo.pop();order.append(u)
        for v,l in G[u].items():
            if v not in par:
                par[v]=u;paths[v]=l;todo.append(v)
    pos={u:i for i,u in enumerate(order)};size={u:1 for u in order}
    signed={u:(Q(0) if z is None else z.get(u,Q(0))) for u in G}
    for u in reversed(order[1:]):
        size[par[u]]+=size[u]
        signed[par[u]]+=signed[u]
    def ancestor(u,v):return pos[u]<=pos[v]<pos[u]+size[u]
    dist={}
    for u in G:
        todo=[(u,None,Q(0))]
        while todo:
            v,p,t=todo.pop();dist[u,v]=t
            todo.extend((w,v,t+l) for w,l in G[v].items() if w!=p)
    V=tuple(order[1:]); n=len(V)
    H=(Q(1),)*n if scaling is None else tuple(map(Q,scaling))
    if len(H)!=n or any(t<=0 for t in H):raise ValueError("bad row scaling")
    row=[Q(0)]*n; true=(Q(0),Q(0)); ngood=0
    for i,u in enumerate(V):
        a=paths[u]
        if z is not None:
            true=_plus(true,_scale(pow_interval(a,q,bits),-2*signed[u]**2))
        for j,v in enumerate(V[:i]):
            b=paths[v]
            g=min(dist[x,y] for x in (u,par[u]) for y in (v,par[v]))
            k=pair_interval(a,b,g,q,bits)[1]
            eta=-1 if ancestor(u,v) or ancestor(v,u) else 1
            if z is None or eta*signed[u]*signed[v]>0:
                row[i]+=k*H[j];row[j]+=k*H[i];ngood+=1
            if z is not None:
                true=_plus(true,_scale(_cross(a,b,g,q,bits),
                                       2*eta*signed[u]*signed[v]))
    bound=max(a/h for a,h in zip(row,H))
    out=dict(row_upper=bound,strict_sufficient=bound<1,
             ordered_edges=tuple((par[u],u,paths[u]) for u in V),
             unmarked_branches=len(G)-len(M),retained_pairs=ngood)
    if z is not None:out["direct"]=true
    return out


if __name__=="__main__":
    print(certificate([("r",i,4**i) for i in range(3)],("r",0,1,2),Q(8,5)))
