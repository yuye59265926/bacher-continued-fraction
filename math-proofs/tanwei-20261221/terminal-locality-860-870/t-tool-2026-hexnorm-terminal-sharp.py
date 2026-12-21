"""Hex-norm planar grid clipping/averaging and sharp terminal obstructions.
Target norm is max(|x|,|y|,|x+y|). A391 alongside for lower constructions;
its three other dependencies are inherited. Exact Euclidean-independent code.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import runpy

def norm(p):
    x,y=p
    return max(abs(x),abs(y),abs(x+y))

def add(x,y):return tuple(a+b for a,b in zip(x,y,strict=True))
def negate(x):return tuple(-a for a in x)
def sub(x,y):return add(x,negate(y))
def scale(t,x):return tuple(t*a for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))


def radial_clip(p,centre,radius):
    """Nonexpansive radial retraction, exact for rational inputs."""
    p=tuple(map(Q,p));centre=tuple(map(Q,centre));r=Q(radius)
    if r<0:raise ValueError("negative radius")
    z=sub(p,centre);a=norm(z)
    return p if a<=r else add(centre,scale(r/a,z))


def box_average(vertices,edges,pins,L,local):
    """Uniform average over integer box shifts and exact norm clip.
    local(V_box,E_box,pins_box) must return a unit-feasible layout.  Exhaustive
    L^k shifts, cached per actual island; not a claim of optimal running time.
    Each edge must be a unit axis edge in the kth domain lattice.
    """
    V=list(vertices);E=list(edges);P={u:tuple(map(Q,p)) for u,p in pins.items()}
    S=set(V)
    if not V or len(S)!=len(V) or not P.keys()<=S or type(L) is not int or L<1:
        raise ValueError("bad graph or band length")
    k=len(V[0])
    if not k or any(len(u)!=k or any(type(x) is not int for x in u) for u in V):
        raise ValueError("expected integer lattice coordinates")
    if any(u not in S or v not in S or sum(abs(a-b) for a,b in zip(u,v,strict=True))!=1 for u,v in E):
        raise ValueError("not a unit axial domain edge")
    centre=next(iter(P.values()),(Q(0),Q(0)))
    D=max((norm(sub(p,q)) for p in P.values() for q in P.values()),default=Q(0))
    if not D:return {v:centre for v in V},Q(0)
    y={v:(Q(0),Q(0)) for v in V}; C={}
    for sh in product(range(L),repeat=k):
        block={u:tuple((a-b)//L for a,b in zip(u,sh,strict=True)) for u in V}
        M={}; K={}
        for u in V:
            i=block[u];M.setdefault(i,[]).append(u);K.setdefault(i,[])
        for u,v in E:
            if block[u]==block[v]:K[block[u]].append((u,v))
        for i,F in M.items():
            F=tuple(F);Q0={u:P[u] for u in F if u in P}
            if F not in C:
                z=local(F,K[i],Q0)
                if set(z)!=set(F) or any(tuple(z[u])!=p for u,p in Q0.items()) or any(
                        len(z[u])!=2 for u in F):
                    raise ValueError("local routine changed vertices or anchors")
                if any(norm(sub(z[u],z[v]))>1 for u,v in K[i]):
                    raise ValueError("local routine not unit-feasible")
                C[F]={u:radial_clip(z[u],centre,D) for u in F}
                assert all(norm(sub(C[F][u],C[F][v]))<=1 for u,v in K[i])
            for u in F:y[u]=add(y[u],C[F][u])
    y={u:scale(Q(1,L**k),p) for u,p in y.items()}
    b=1+Q(1,L)*max(Q(0),2*D-1)
    assert all(y[u]==p for u,p in P.items())
    assert all(norm(sub(y[u],y[v]))<=b for u,v in E)
    return y,b


V0=(Q(1),Q(-1,2));V1=(Q(-1,2),Q(1));V2=(Q(-1,2),Q(-1,2))
F0=(1,0);F1=(0,1);F2=(-1,-1)
u=(V0,negate(V2),V1,negate(V0),V2,negate(V1))
g=(F0,negate(F2),F1,negate(F0),F2,negate(F1))
word=(0,1,0,5,4,3,2,3)


def build(k,n,M):
    G=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-planar-target-all-grid-dimensions.py")))
    D=G["build"](k,n,M)
    X={};F={};B={v:(0,0) for v in D["Y"]}
    for v,w,c in D["host_edges"]:
        da=sub(w,v);j=next(i for i,x in enumerate(da) if x);d=da[j]
        seq=(2*c,)*3+tuple((2*c+i)%6 for i in word)+((2*c+3)%6,)*3
        W=[G["shift"](scale(14,v),j,d*i) for i in range(15)]
        z=(Q(0),Q(0));X[W[0]]=z
        for i,f in enumerate(seq):
            z=add(z,u[f]);p,q=W[i:i+2]
            X[q]=z;F[p,q]=g[f]
            assert norm(u[f])==1 and dot(u[f],g[f])==1
            B[p]=add(B[p],g[f]);B[q]=sub(B[q],g[f])
        assert z==(0,0)
    assert all(B[v]==(0,0) for v in D["permanent"])
    z0={v:u[i] for i,v in enumerate(g)}
    Y={w:sub(X[v],z0[B[v]]) for v,w in D["leaf"].items()}
    K=D["K"];t=Q(1,32*(K+1));s=1/(1-t)
    P={w:add(scale(s,p),(t*Q(i+1,100*(len(Y)+1)),0))
       for i,(w,p) in enumerate(Y.items())}
    assert len(set(P.values()))==len(P)
    assert all(norm(p)<Q(17,2) for p in P.values())
    return D|dict(Y=X,base_leaves=Y,targets=P,dual=F,dual_leaf=B,t=t,s=s,
                  flow=G["A"]["batch_flow"])


def projection(pairs):
    P=list(pairs);a,q=P[0]
    bq=next(((b,p) for b,p in P[1:] if a[0]*b[1]!=a[1]*b[0]),None)
    if bq is None:z=scale(Q(q,dot(a,a)),a)
    else:
        b,p=bq;d=a[0]*b[1]-a[1]*b[0]
        z=(Q(q*b[1]-p*a[1],d),Q(a[0]*p-b[0]*q,d))
    if any(dot(f,z)!=q for f,q in P):raise ValueError("incompatible dual projections")
    return z


def place(d,retained):
    R=set(retained);X=d["Y"];T=d["targets"];J=d["spine"];L=d["leaf"];t=d["t"];s=d["s"]
    if not R<=T.keys() or len(R)>d["M"]:raise ValueError("unsupported retained labels")
    need=d["permanent"]|{v:4 for v,w in L.items() if w in R}
    H,C=d["flow"](X,J,need,d["K"])
    if H is None:raise ValueError(f"infeasible; blocking cut {C!r}")
    P={v:[] for v in X}
    for (v,w),f in H.items():
        g=d["dual"][v,w]
        P[v].append((g,1+f));P[w].append((negate(g),1-f))
    z={v:projection(q) for v,q in P.items()}
    assert all(norm(p)<=2*(d["K"]+1) for p in z.values())
    y={v:scale(s,add(x,scale(t,z[v]))) for v,x in X.items()}
    y.update({w:T[w] if w in R else y[v] for v,w in L.items()})
    ell={(v,w):norm(sub(y[v],y[w])) for v,w in d["edges"]}
    assert all(x<1 for x in ell.values())
    return y,ell
