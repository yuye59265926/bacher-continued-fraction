"""A425: sign-path / Riesz certificate for powered tree distances.

Only Python stdlib. Rational edges, rational zero-sum marked charges,
rational 1<q<2. All returned power/sine bounds are outward rationals.
This is a sufficient certificate, not a fixed-tree critical exponent solver.
"""
from fractions import Fraction as Q
from math import isqrt


def _iroot(x,k):
    if x<2 or k==1: return x
    lo,hi=0,1 << ((x.bit_length()+k-1)//k)
    while hi-lo>1:
        m=(lo+hi)//2
        if m**k<=x:lo=m
        else:hi=m
    return lo


def power_interval(x,q,bits=36):
    x,q=Q(x),Q(q)
    if x<0 or q<=0 or bits<1: raise ValueError("bad power/precision")
    u,v=q.numerator,q.denominator
    s=1<<bits; A=x.numerator**u*s**v; B=x.denominator**u
    l=_iroot(A//B,v)
    return Q(l,s),Q(l if l**v*B==A else l+1,s)


def _atan_interval(x,eps):
    x2=x*x
    t=x; j=0; partial=Q(0)
    while True:
        partial+=t/(2*j+1) if j%2==0 else -t/(2*j+1)
        j+=1;t*=x2; err=t/(2*j+1)
        if err<=eps:
            return min(partial,partial+(err if j%2==0 else -err)),max(
                       partial,partial+(err if j%2==0 else -err))


def pi_interval(bits=36):
    eps=Q(1,1<<(bits+5))
    a,b=_atan_interval(Q(1,5),eps)
    c,d=_atan_interval(Q(1,239),eps)
    return 16*a-4*d,16*b-4*c


def sine_factor(q,bits=36):
    """Bounds sin(pi*(q-1)/2) by Machin and alternating Taylor."""
    q=Q(q)
    if not 1<q<2 or bits<1: raise ValueError("need 1<q<2")
    a,b=pi_interval(bits)
    x,y=(q-1)*a/2,(q-1)*b/2
    eps=Q(1,1<<(bits+2))
    t=x; partial=Q(0);j=0
    while True:
        partial+=t if j%2==0 else -t
        j+=1;t*=x*x/((2*j)*(2*j+1))
        if t<=eps: break
    other=partial+(t if j%2==0 else -t)
    return max(Q(0),min(partial,other)),min(Q(1),max(partial,other)+y-x)


def _plus(A,B):return A[0]+B[0],A[1]+B[1]


def _scale(A,x):
    return (x*A[0],x*A[1]) if x>=0 else (x*A[1],x*A[0])


def _sqrt_hi(x,bits):
    s=1<<bits;x=Q(x)
    a=isqrt(x.numerator*s*s//x.denominator)
    return Q(a if a*a*x.denominator==x.numerator*s*s else a+1,s)


def sign_paths(edges,charges,root=None):
    """Rooted disjoint constant-sign radial paths; reports labelled edges."""
    z={v:Q(x) for v,x in charges.items()}
    if sum(z.values()) or not any(z.values()):
        raise ValueError("need nonzero zero-sum charges")
    if root is None:root=next(v for v,x in z.items() if x)
    if root not in z: raise ValueError("use a marked root")
    G={u:[] for u in z}; ee=[]
    for u,v,w in edges:
        w=Q(w)
        if u==v or w<=0:raise ValueError("positive tree edges needed")
        G.setdefault(u,[]).append((v,w));G.setdefault(v,[]).append((u,w))
        ee.append((u,v,w))
    if len(ee)!=len(G)-1:raise ValueError("expected a tree")
    par={root:None}; length={}; child={v:[] for v in G}; depth={root:Q(0)}
    todo=[root]; order=[]
    while todo:
        u=todo.pop();order.append(u)
        for v,w in reversed(G[u]):
            if v not in par:
                par[v]=u;child[u].append(v);length[v]=w
                depth[v]=depth[u]+w;todo.append(v)
    if len(order)!=len(G):raise ValueError("expected a connected tree")
    Z={u:z.get(u,Q(0)) for u in G}; sz={u:1 for u in G}
    cont={}; inc=set(); pos={u:i for i,u in enumerate(order)}
    for u in reversed(order):
        if u!=root:
            Z[par[u]]+=Z[u];sz[par[u]]+=sz[u]
        if u!=root and Z[u]:
            j=next((v for v in child[u] if Z[v]*Z[u]>0),None)
            if j is not None:
                cont[u]=j;inc.add(j)
            else:
                assert z.get(u,Q(0))*Z[u]>0
    paths=[];owner={}
    for u in order:
        if u not in length or not Z[u] or u in inc: continue
        path=[];j=u
        while True:
            path.append(j);owner[j]=len(paths)
            if j not in cont:break
            j=cont[j]
        paths.append(tuple(path))
    assert len(owner)==sum(v in length and bool(Z[v]) for v in G)
    assert len(paths)<=sum(bool(x) for x in z.values())-bool(z[root])
    def comparable(u,v):
        return (pos[u]<=pos[v]<pos[u]+sz[u] or pos[v]<=pos[u]<pos[v]+sz[v])
    A=set()
    active=tuple(owner)
    for i,u in enumerate(active):
        for v in active[:i]:
            a,b=owner[u],owner[v]
            if a!=b and ((Z[u]*Z[v]>0)!=comparable(u,v)):
                A.add(tuple(sorted((a,b))))
    return dict(paths=tuple(paths),edges=tuple(ee),root=root,par=par,length=length,
                depth=depth,flow=Z,interaction=tuple(sorted(A)),marks=z)


def graph_ratio(path_data,weights=None):
    """Rational Collatz row-ratio upper on the interaction graph radius."""
    n=len(path_data["paths"])
    h=(Q(1),)*n if weights is None else tuple(map(Q,weights))
    if len(h)!=n or any(x<=0 for x in h):
        raise ValueError("one positive scaling per path")
    v=[Q(0)]*n
    for i,j in path_data["interaction"]:
        v[i]+=h[j]; v[j]+=h[i]
    return max(v[i]/h[i] for i in range(n))


def witness(edges,charges,q,bits=36,root=None,direct=False):
    """Proof-scale Riesz upper on z'D^q z, with optional direct interval."""
    P=sign_paths(edges,charges,root)
    q=Q(q);rho=sine_factor(q,bits)[1]
    E=[]
    for path in P["paths"]:
        lengths=P["length"];depth=P["depth"];Z=P["flow"]
        selfe=(Q(0),Q(0))
        for i,v in enumerate(path):
            vv=power_interval(lengths[v],q,bits)
            selfe=_plus(selfe,_scale(vv,2*Z[v]*Z[v]))
            for u in path[:i]:
                x,y=depth[u],depth[v]
                l,k=lengths[u],lengths[v]
                ds=(y-x+l,y-x-k,y-x,y-x+l-k)
                packs=[power_interval(d,q,bits) for d in ds]
                R=_plus(_plus(packs[0],packs[1]),
                        _scale(_plus(packs[2],packs[3]),-1))
                selfe=_plus(selfe,_scale(R,2*Z[u]*Z[v]))
        E.append((max(Q(0),selfe[0]),selfe[1]))
    b=-sum(x[0] for x in E)+2*rho*sum(
        _sqrt_hi(E[i][1]*E[j][1],bits) for i,j in P["interaction"])
    out=dict(upper=b,energy=tuple(E),sine_upper=rho,path_data=P)
    if direct:
        G={v:[] for v in P["par"]}
        for u,v,l in P["edges"]:
            G[u].append((v,l));G[v].append((u,l))
        z=P["marks"]; total=(Q(0),Q(0))
        for u,x in z.items():
            todo=[(u,None,Q(0))]
            while todo:
                v,p,d=todo.pop()
                if v in z and x*z[v]:
                    total=_plus(total,_scale(power_interval(d,q,bits),x*z[v]))
                todo.extend((w,v,d+l) for w,l in G[v] if w!=p)
        out["direct"]=total
    return out


if __name__=="__main__":
    z={0:-1,1:Q(1,3),2:Q(1,3),3:Q(1,3)}
    T=witness([(0,i,1) for i in range(1,4)],z,Q(6,5),direct=True)
    print("upper:",T["upper"],"direct:",T["direct"],
          "interaction:",T["path_data"]["interaction"])
