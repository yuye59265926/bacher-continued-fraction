"""A383: exact rational spherical patch gluing and Hilbert retraction."""
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict


def dot(a,b): return sum(x*y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def q(a): return dot(a,a)


def solve(A,b):
    n=len(A); W=[list(map(F,r))+[F(c)] for r,c in zip(A,b)]
    for i in range(n):
        j=next((j for j in range(i,n) if W[j][i]),None)
        if j is None: return None
        W[i],W[j]=W[j],W[i]
        c=W[i][i]; row=W[i]=[x/c for x in W[i]]
        for j in range(n):
            if j!=i and W[j][i]:
                c=W[j][i]; W[j]=[x-c*y for x,y in zip(W[j],row)]
    return tuple(r[-1] for r in W)


def power_center(centers,radii2):
    """Minimize max(||y-center||^2-radii2), with exact active support."""
    C=tuple(tuple(map(F,a)) for a in centers); R=tuple(map(F,radii2))
    if not C or len(C)!=len(R): raise ValueError("need at least one matched ball")
    d=len(C[0])
    if not d or any(len(c)!=d for c in C): raise ValueError("dimension mismatch")
    for k in range(1,min(d+1,len(C))+1):
        for J in combinations(range(len(C)),k):
            i,*ii=J
            base=C[i]; v=[sub(C[j],base) for j in ii]
            beta=solve([[2*dot(a,b) for b in v] for a in v],
                       [q(a)+R[i]-R[j] for j,a in zip(ii,v)])
            if beta is None or min(beta,default=0)<0 or sum(beta)>1:
                continue
            x=tuple(z+sum(t*a[j] for a,t in zip(v,beta)) for j,z in enumerate(base))
            lev=q(sub(x,base))-R[i]
            if all(q(sub(x,a))-r<=lev for a,r in zip(C,R)):
                return dict(center=x,level=lev,support=J,weights=(1-sum(beta),)+beta)
    raise ArithmeticError("no power-center support")


def exact_retract(n,sqdist,pins,dimension):
    """For a valid squared Hilbert distance table, extend a 1-Lipschitz pin map."""
    out={i:tuple(map(F,p)) for i,p in pins.items()}
    if not set(out)<=set(range(n)) or any(len(x)!=dimension for x in out.values()):
        raise ValueError("bad pin inventory")
    if any(q(sub(out[i],out[j]))>sqdist(i,j) for i,j in combinations(out,2)):
        raise ValueError("pins are not a contraction from the lifted cloud")
    for i in range(n):
        if i in out: continue
        if not out:
            out[i]=(F(0),)*dimension
        else:
            names=tuple(out)
            b=power_center((out[j] for j in names),(sqdist(i,j) for j in names))
            if b["level"]>0:
                raise ValueError("point extension failed: squared data may not be Hilbert")
            out[i]=b["center"]
    return tuple(out[i] for i in range(n))


def tree_bands(n,edges,L,root=0):
    """Return components and rational unit-norm two-band cutoffs for a tree."""
    L=F(L); edges=tuple((i,j,F(l)) for i,j,l in edges)
    if n<1 or len(edges)!=n-1 or L<=0 or not 0<=root<n:
        raise ValueError("bad tree or scale")
    adj=[[] for _ in range(n)]
    for u,v,l in edges:
        if not (0<=u<n and 0<=v<n and u!=v and l>0): raise ValueError("bad edge")
        adj[u].append((v,l)); adj[v].append((u,l))
    depth={root:F(0)}; stack=[(root,-1)]
    while stack:
        u,par=stack.pop()
        for v,l in adj[u]:
            if v==par: continue
            if v in depth: raise ValueError("cycle")
            depth[v]=depth[u]+l; stack.append((v,u))
    if len(depth)!=n: raise ValueError("disconnected")
    bands=defaultdict(dict)
    for v,h in depth.items():
        x=h/L; j=x.numerator//x.denominator; t=x-j
        bands[j-1][v]=(1-t*t)/(1+t*t)
        if t:
            bands[j][v]=2*t/(1+t*t)
    parts=[]; weights=[{} for _ in range(n)]
    for B in bands.values():
        rest=set(B)
        for u in B:
            if u not in rest: continue
            todo=[u]; rest.remove(u); part=[]
            while todo:
                v=todo.pop(); part.append(v)
                for w,l in adj[v]:
                    if w in rest: rest.remove(w); todo.append(w)
            idx=len(parts); parts.append(tuple(sorted(part)))
            for v in part: weights[v][idx]=B[v]
    return dict(n=n,parts=tuple(parts),weights=tuple(weights),gamma=2/L,edges=edges)


def spherical_glue(cover,patches,pins,R2,shift=True):
    """Compile spherical patch layouts to an exact rational Euclidean layout.

    shift=False is valid if dot products of pinned values are nonnegative
    (or if the provided lift happens to be a contraction on actual pins).
    """
    n,parts,bags,gamma,edges=(cover[k] for k in ("n","parts","weights","gamma","edges"))
    R2=F(R2)
    X=tuple({i:tuple(map(F,x)) for i,x in t.items()} for t in patches)
    pins={i:tuple(map(F,x)) for i,x in pins.items()}
    if len(X)!=len(parts) or R2<=0 or not X or not X[0]:
        raise ValueError("need one nonempty spherical assignment per patch")
    d=len(next(iter(X[0].values())))
    if any(set(X[s])!=set(P) for s,P in enumerate(parts)):
        raise ValueError("patch membership mismatch")
    for i,B in enumerate(bags):
        if sum(x*x for x in B.values())!=1 or min(B.values())<0:
            raise ValueError("cutoff not a nonnegative unit vector")
        for s,w in B.items():
            y=X[s][i]
            if len(y)!=d or q(y)!=R2 or (i in pins and y!=pins[i]):
                raise ValueError("local point off sphere or inconsistent pinned value")
    for u,v,l in edges:
        g=sum((bags[u].get(s,0)-bags[v].get(s,0))**2 for s in bags[u].keys()|bags[v].keys())
        if g>(gamma*l)**2: raise ValueError("cover has insufficient cutoff slope")
        if any(q(sub(X[s][u],X[s][v]))>l*l for s in bags[u].keys()&bags[v].keys()):
            raise ValueError("patch violates a true edge")
    Rextra=R2 if shift else F(0); H=R2+Rextra
    D={}
    for i,j in combinations(range(n),2):
        D[i,j]=2*H-2*sum(bags[i][s]*bags[j][s]*(dot(X[s][i],X[s][j])+Rextra)
                          for s in bags[i].keys()&bags[j].keys())
    def sqdist(i,j):
        return D[min(i,j),max(i,j)] if i!=j else F(0)
    radius2=1+H*gamma**2
    assert all(sqdist(i,j)<=l*l*radius2 for i,j,l in edges)
    Y=exact_retract(n,sqdist,pins,d)
    assert all(Y[i]==p for i,p in pins.items())
    assert all(q(sub(Y[i],Y[j]))<=sqdist(i,j) for i,j in D)
    actual=max((q(sub(Y[i],Y[j]))/(l*l) for i,j,l in edges),default=F(0))
    return dict(points=Y,edge_bound2=radius2,observed_edge_bound2=actual,hilbert_dist2=D)
