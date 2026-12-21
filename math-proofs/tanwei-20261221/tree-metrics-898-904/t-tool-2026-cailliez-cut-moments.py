"""A421: exact cut/first-moment witnesses for Cailliez additive distance.

Tree edge triples, charge dict (keys are all marked vertices, zeros accepted).
Returns diameter, centered signed-cut moments, and exact quadratic value.
No distance matrix. Only Python stdlib. All operations are rational.
"""
from fractions import Fraction as Q
from math import isqrt


def _orient(adj, root):
    n=len(adj)
    parent=[-1]*n; parent[root]=root
    ell=[Q(0)]*n; depth=[Q(0)]*n
    order=[root]
    for u in order:
        for v,l in adj[u]:
            if parent[v]==-1:
                order.append(v); parent[v]=u; ell[v]=l; depth[v]=depth[u]+l
    if len(order)!=n:
        raise ValueError("expected a connected tree")
    return parent,ell,depth,order


def _center(adj, marks):
    parent,ell,depth,order=_orient(adj,next(iter(marks)))
    far=[None]*len(adj)
    D=Q(-1); L=R=None
    for u in reversed(order):
        f=(Q(0),u) if u in marks else None
        for v,l in adj[u]:
            if v==u or parent[v]!=u or far[v] is None: continue
            d,x=far[v]; d+=l
            if f is not None and d+f[0]>D:
                D,L,R=d+f[0],f[1],x
            if f is None or d>f[0]: f=(d,x)
        far[u]=f
    if L is None or D<=0:
        raise ValueError("positive marked diameter is required")
    parent,ell,depth,_=_orient(adj,L)
    mid=D/2
    v=R
    while depth[parent[v]]>mid:
        v=parent[v]
    if depth[v]==mid:
        return v,D
    u=parent[v]
    if depth[u]==mid:
        return u,D
    t=len(adj); a=mid-depth[u]; b=depth[v]-mid
    assert a>0 and b>0
    adj[u]=[(w,l) for w,l in adj[u] if w!=v]+[(t,a)]
    adj[v]=[(w,l) for w,l in adj[v] if w!=u]+[(t,b)]
    adj.append([(u,a),(v,b)])
    return t,D


def cut_moments(edges, charge):
    """Exact oriented cut integrals, rooted at a marked diameter midpoint."""
    z={x:Q(t) for x,t in charge.items()}
    if sum(z.values()) or not any(z.values()):
        raise ValueError("use a nonzero zero-sum charge")
    E0=[(x,y,Q(l)) for x,y,l in edges]
    ind={x:i for i,x in enumerate(z)}
    for u,v,l in E0:
        if u==v or l<0: raise ValueError("expected tree, nonnegative lengths")
        ind.setdefault(u,len(ind)); ind.setdefault(v,len(ind))
    if len(E0)!=len(ind)-1: raise ValueError("expected a tree")
    adj=[[] for _ in ind]
    for u,v,l in E0:
        a,b=ind[u],ind[v]; adj[a].append((b,l)); adj[b].append((a,l))
    mark_ids={ind[u] for u in z}
    root,D=_center(adj,mark_ids)
    par,ell,depth,order=_orient(adj,root)
    rad=D/2
    assert all(depth[i]<=rad for i in mark_ids)
    if sum(depth[ind[u]]*t for u,t in z.items())<0:
        z={u:-t for u,t in z.items()}
    Z=[Q(0)]*len(adj); Y=[Q(0)]*len(adj)
    for u,t in z.items(): Z[ind[u]]=t
    E=J=V=Q(0)
    for v in reversed(order[1:]):
        l=ell[v]; q=Z[v]; y=Y[v]; u=par[v]
        E+=l*q*q
        J+=l*q*y+l*l*q*q/2
        V+=l*y*y+l*l*q*y+l*l*l*q*q/3
        Z[u]+=q; Y[u]+=y+l*q
    S=sum(t for t in z.values() if t>0)
    uplus=sum(t*(rad-depth[ind[u]]) for u,t in z.items() if t>0)
    uminus=sum(-t*depth[ind[u]] for u,t in z.items() if t<0)
    assert Z[root]==0 and Y[root]==rad*S-uplus-uminus
    return dict(m=len(z),diameter=D,radius=rad,S=S,Y=Y[root],E=E,J=J,V=V,
                norm2=sum(t*t for t in z.values()),
                p=sum(t>0 for t in z.values()),q=sum(t<0 for t in z.values()),
                outer_deficit=uplus,inner_radius=uminus)


def witness_value(M,c):
    """Positive value certifies non-Euclidean common padding c>=0."""
    c=Q(c)
    if c<0: raise ValueError("nonnegative addend required")
    return 2*M["Y"]**2-8*M["J"]-4*c*M["E"]-c*c*M["norm2"]


def sqrt_bracket(x,bits=40):
    x=Q(x)
    if x<0 or bits<1: raise ValueError("positive precision and x>=0")
    s=1<<bits
    a=Q(isqrt(x.numerator*s*s//x.denominator),s)
    return a,(a if a*a==x else a+Q(1,s))


def universal_upper(m,diameter,bits=40):
    """Safe exact rational upper on every m-marked tree of given diameter."""
    d=Q(diameter)
    if type(m) is not int or m<2 or d<0: raise ValueError("bad m/diameter")
    a,b=sqrt_bracket(Q(m,2),bits)
    U=max(Q(35),(Q(m,2)+35)/(a+1))
    return (d/2)*min(U,b+Q(2,3))


if __name__=="__main__":
    e=Q(1,100)
    E=[("r","v",Q(1,2)),("v","a",Q(1,2)),("v","b",Q(1,2)),
       ("r","cap",Q(1)),("v","p",e),("r","n",e)]
    M=cut_moments(E,{"p":2,"a":Q(-1,2),"b":Q(-1,2),"n":-1,"cap":0})
    print(M)
    print("zero-addend witness:",witness_value(M,0))
    print("m=10000, diameter 2 universal addend upper",universal_upper(10000,2))
