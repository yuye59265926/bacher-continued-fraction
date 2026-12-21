"""Planar binary stretch obstruction and exact linear-time tree routing.

Usage: build([20,32,56]), then place(data, selected_leaf_parents). The
argument of build is any nonempty level-length list q_l=8+6k_l, k_l>=0.
rho_lengths constructs nondecreasing lengths for uniform volume-growth
applications, using a rational rho. The all-selected obstruction gap
is >t/3; any M selected pins are strictly feasible at the true edge
budget 1. Ideal targets are symbolic in the physical chart (x,sqrt(3)y);
their independent perturbations are also in that same plane.
Direct siblings A389, A396, A398; transitive A387, A395.
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from itertools import combinations
import runpy

p=Path(__file__)
def _load(stem):
    return runpy.run_path(str(p.with_name(f"t-tool-2026-{stem}.py")))

A=_load("planar-folded-wire")
B=_load("weighted-binary-tree-helly")
wire=_load("stretched-terminal-obstructions")["padded_wire"]
D,Z=A["D"],A["ZERO"]
add,sub,sc,dot,junction=(A[k] for k in ("plus","minus","scale","dot","junction_projection"))
sgn=B["linear_radical_sign"]


def rho_lengths(rho, height):
    rho=Q(rho)
    if rho<=1 or type(height) is not int or height<1:
        raise ValueError("rho>1 and a positive integer height required")
    return [8+6*(-(-rho**j//1)) for j in range(1,height+1)]


def _sqrt_q(x):
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    return Q(a,b) if a*a==x.numerator and b*b==x.denominator else None


def _xkey(P):
    a,b,m=P
    u=_sqrt_q(m)
    if u is not None:return a[0]+b[0]/u,Q(0)
    u=_sqrt_q(m/3)
    if u is None:raise ArithmeticError("unexpected radical in folded wire")
    return a[0],b[0]/(3*u)


def build(q):
    q=tuple(q)
    if not q or any(type(l) is not int or l<8 or l%6!=2 for l in q):
        raise ValueError("each level needs 8+6k segments")
    H=len(q);K=16*sum(q);t=Q(1,64*(K+1)**2);s=1/(1-t/2)
    N=(1<<(H+1))-1
    X={(0,v):Z for v in range(N)};W={};level={};C={};O=[(0,0)];bottom=[]
    paths=[];support=[]
    for v in range((1<<H)-1):
        l=(v+1).bit_length()
        for u,c in zip((2*v+1,2*v+2),[i for i in range(3) if i!=C.get(v,-1)]):
            C[u]=c;length=q[l-1]
            P=[(0,v)]+[(1,u,j) for j in range(1,length)]+[(0,u)]
            O.extend(P[1:]);paths.append(P)
            support.extend(P[1:-1])
            if l==H:bottom.extend(P[1:-1])
            for v0,y in zip(P,wire(c,(length-8)//6),strict=True):X[v0]=y
            mass=Q(1,1<<l)
            for j,e in enumerate(zip(P,P[1:])):
                W[e]=mass if j==length-1 else 2*mass
                level[e]=l
    assert len(O)==len(X)==len(W)+1 and len(bottom)==2**H*(q[-1]-1)
    m={v:Q(0) for v in X};B0={v:Z for v in X};degree=dict.fromkeys(X,0)
    for (u,v),c in W.items():
        e=sub(X[v],X[u]);assert dot(e,e,D)==1
        B0[u]=add(B0[u],sc(c,e));B0[v]=sub(B0[v],sc(c,e))
        m[u]+=c;m[v]+=c;degree[u]+=1;degree[v]+=1
    P={v:m[v] for v,r in degree.items() if r==3}
    assert all(v[0]==0 and B0[v]==Z and m[v]==3*Q(1,1<<((v[1]+1).bit_length()-1))
               for v in P)
    T={}
    for v in X:
        if v in P:continue
        assert dot(X[v],X[v],D)<=16
        load=sc(1/m[v],B0[v])
        z=dot(load,load,D);assert 0<z<=1
        T[v]=(sc(s,X[v]),sc(-s,load),z)
    # Avoid all x-ties without pairwise comparisons among the many pins.
    # There are a bounded number of exact, unperturbed abscissa types.
    keys={v:_xkey(p) for v,p in T.items()};ds=[]
    for (a,b),(c,d) in combinations(set(keys.values()),2):
        e,f=a-c,b-d
        if sgn(e,3*f,3)<0:e,f=-e,-f
        ds.append((e,f))
    delta=t/100
    while any(sgn(e-delta,3*f,3)<=0 for e,f in ds):delta/=2
    targets={}
    for i,(v,(a,b,z)) in enumerate(T.items(),1):
        targets[v]=(add(a,(delta*Q(i,len(T)+1),Q(0))),b,z)
    assert len({_xkey(P0) for P0 in targets.values()})==len(targets)
    return dict(q=q,height=H,paths=paths,order=O,weights=W,levels=level,X=X,t=t,s=s,K=K,
                M=len(support)//2,bottom=bottom,support=support,m=m,targets=targets,permanent=P)


def route(d, selected):
    """Return upper-to-lower signed flow. Negative divergence at demand vertices."""
    R=set(selected)
    if len(R)>d["M"] or not R<=d["targets"].keys():
        raise ValueError("selected terminals exceed the guarantee")
    W=d["weights"];O=d["order"];m=d["m"]
    sink=set(d["support"])-R
    need=d["permanent"]|{v:2*m[v] for v in R}
    total=sum(need.values(),Q(0))
    net={u:need.get(u,Q(0))-(total/len(sink) if u in sink else 0) for u in O}
    roots={v:u for u,v in W}
    F={}
    for v in reversed(O[1:]):
        u=roots[v];f=net[v]
        assert abs(f)<=d["K"]*W[u,v]
        F[u,v]=f
        net[u]+=net[v]
    assert not net[O[0]]
    return F


def place(d,selected):
    R=set(selected);T=d["targets"];X=d["X"];W=d["weights"];t=d["t"];s=d["s"]
    G=route(d,R);P={v:[] for v in X}
    for (u,v),f in G.items():
        a=sub(X[v],X[u]);z=f/W[u,v]
        P[u].append((a,1+z));P[v].append((sc(-1,a),1-z))
    V={v:sc(e[0][1],e[0][0]) if len(e)==1 else junction(e) for v,e in P.items()}
    Y={v:sc(s,add(x,sc(t,V[v]))) for v,x in X.items()}
    edge2={(u,v):dot(sub(Y[v],Y[u]),sub(Y[v],Y[u]),D) for u,v in W}
    leaves={v:T[v] if v in R else Y[v] for v in T}
    for v in R:
        a,b,m=T[v];z=sub(Y[v],a)
        assert sgn(dot(z,z,D)+dot(b,b,D)/m-1,-2*dot(z,b,D),m)<0
    assert all(x<1 for x in edge2.values())
    return Y,leaves,edge2,G
