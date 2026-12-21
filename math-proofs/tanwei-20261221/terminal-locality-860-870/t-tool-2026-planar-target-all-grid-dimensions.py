"""All grid dimensions k>=2, exact planar-target terminal obstructions.
Dependency: neighboring A390 t-tool-2026-planar-grid-terminal-closing.py
(and its A389/A387 dependencies). Input domain Z^k, target always R^2.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-planar-grid-terminal-closing.py")))
D=A["D"];ZERO=A["Z0"]
plus,minus,scale,dot,shift,ceilroot,wire=(A[f] for f in
     ("plus","minus","scale","dot","shift","ceilroot","padded_wire"))
place=A["place"]


def degree_three_host(k,n):
    """Cycle of adjacent signed-axis ports, with a connected fiber per grid site.
    Returns host points, (u,v,color), and vertex -> coarse fiber map.
    """
    if k<2 or n<2:
        raise ValueError("need k,n >= 2")
    coarse=list(product(range(n),repeat=k))
    zero=(0,)*k
    port=[shift(zero,a,d) for d in (1,-1) for a in range(k)]
    E=[];fib={}
    def register(u,v):
        if u in fib:
            raise ArithmeticError("site or port collision")
        fib[u]=v
    for v in coarse:
        z=scale(5,v)
        R=[plus(z,p) for p in port]
        for u in R:register(u,v)
        for i,p in enumerate(port):
            j=(i+1)%(2*k)
            x=plus(z,plus(p,port[j]))
            register(x,v)
            E.extend(((R[i],x,0),(x,R[j],1)))
    for v in coarse:
        z=scale(5,v)
        for a in range(k):
            if v[a]+1<n:
                w=shift(v,a,1)
                p,b,c,q=[shift(z,a,i) for i in (1,2,3,4)]
                register(b,v);register(c,w)
                E.extend(((p,b,2),(b,c,0),(c,q,2)))
    assert len({frozenset((u,v)) for u,v,c in E})==len(E)
    assert all(sum(abs(a-b) for a,b in zip(u,v,strict=True))==1 for u,v,c in E)
    adj={u:[] for u in fib}
    for u,v,c in E:adj[u].append(c);adj[v].append(c)
    assert all(2<=len(C)<=3 and len(C)==len(set(C)) for C in adj.values())
    return list(fib),E,fib


def build(k,n,M):
    if M<1:raise ValueError("M must be positive")
    V,E,fib=degree_three_host(k,n)
    if len(V)+13*len(E)<84*M:
        raise ValueError("the subdivided irregular grid must have >=84 M vertices")
    a=2*k*(2*k+1);c=6*k*(a*a+1);q=21*c+13
    R=max(20,ceilroot(42*q**(k-1),k))
    K=4*R*ceilroot(M,k)
    Y={scale(14,u):ZERO for u in V}
    spine=[];leaf={};directions={u:set() for u in V};permanent={}
    for u,v,color in E:
        diff=minus(v,u);a=next(i for i,x in enumerate(diff) if x)
        assert diff[a]==1 or diff[a]==-1
        d=diff[a];b=(a+1)%k
        directions[u].add((a,d));directions[v].add((a,-d))
        P=[shift(scale(14,u),a,d*i) for i in range(15)]
        assert P[-1]==scale(14,v)
        X=wire(color)
        for i in range(1,14):
            if P[i] in Y:raise ArithmeticError("sharing an intended degree-two vertex")
            Y[P[i]]=X[i]
            if 4<=i<=10:leaf[P[i]]=shift(P[i],b,(-1)**i)
            else:permanent[P[i]]=2
        spine.extend(zip(P,P[1:]))
    for u,ds in directions.items():
        v=scale(14,u)
        if len(ds)==3:permanent[v]=3
        else:
            a,d=next((a,d) for a in range(k) for d in (1,-1) if (a,d) not in ds)
            leaf[v]=shift(v,a,d)
    assert len(set(leaf.values()))==len(leaf) and not set(leaf.values())&Y.keys()
    assert not permanent.keys()&leaf.keys() and Y.keys()==permanent.keys()|leaf.keys()
    B={u:ZERO for u in Y}
    for u,v in spine:
        f=minus(Y[v],Y[u]);assert dot(f,f,D)==1
        B[u]=plus(B[u],f);B[v]=minus(B[v],f)
    assert all(B[u]==ZERO for u in permanent)
    assert all(dot(B[u],B[u],D)==1 for u in leaf)
    t=Q(1,64*(K+1)**2);s=1/(1-t)
    T={w:plus(scale(s,minus(Y[u],B[u])),(t*Q(i+1,100*(len(leaf)+1)),Q(0)))
       for i,(u,w) in enumerate(leaf.items())}
    assert len(set(T.values()))==len(T) and all(dot(p,p,D)<Q(289,4) for p in T.values())
    edges=spine+list(leaf.items()); X=Y.keys()|T.keys()
    true={frozenset((u,shift(u,a,1))) for u in X for a in range(k) if shift(u,a,1) in X}
    assert len(true)==len(edges) and true=={frozenset(e) for e in edges}
    return dict(Y=Y,spine=spine,leaf=leaf,targets=T,permanent=permanent,edges=edges,
                K=K,M=M,t=t,s=s,stress_sum=B,host=V,host_edges=E,fibers=fib,
                k=k,n=n,isoperimetric_radius=R,subdivided_iso=q)
