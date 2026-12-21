"""Exact p=4 replay of planar L_p terminal obstructions.
Coordinate (x,y) means physical (x,y/b^3), where a^3=1/2 and b^4=1-a/2.
Only Q(a) is used, no floating root evaluation. Depends on A391 and its chain.
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy
G=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-planar-target-all-grid-dimensions.py")))
flow=G["A"]["batch_flow"]


class C:
    """Q[a]/(a^3-1/2), rational triples; exact real sign by isolation."""
    __slots__=("v",)
    def __init__(self,x=0,y=0,z=0):
        self.v=(Q(x),Q(y),Q(z))
    @staticmethod
    def get(x):
        return x if isinstance(x,C) else C(x)
    def __add__(self,y):
        return C(*(a+b for a,b in zip(self.v,C.get(y).v,strict=True)))
    __radd__=__add__
    def __neg__(self):
        return C(*(-a for a in self.v))
    def __sub__(self,y):
        return self+-C.get(y)
    def __rsub__(self,y):
        return C.get(y)+-self
    def __mul__(self,y):
        if not isinstance(y,C):
            y=Q(y)
            return C(*(y*a for a in self.v))
        p=[Q(0)]*5
        for i,b in enumerate(self.v):
            for j,c in enumerate(y.v):
                p[i+j]+=b*c
        return C(p[0]+p[3]/2,p[1]+p[4]/2,p[2])
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:raise ValueError("nonnegative powers only")
        p=C(1); a=self
        while n:
            if n&1:p=p*a
            a=a*a;n//=2
        return p
    def __eq__(self,b):
        return self.v==C.get(b).v
    def __hash__(self):
        if self.v[1:]==(0,0):return hash(self.v[0])
        return hash(self.v)
    def sign(self):
        c0,c1,c2=self.v
        if not c1 and not c2:return (c0>0)-(c0<0)
        l,u=Q(3,4),Q(4,5)
        while True:
            lo=c0+c1*(l if c1>=0 else u)+c2*(l if c2>=0 else u)**2
            hi=c0+c1*(u if c1>=0 else l)+c2*(u if c2>=0 else l)**2
            if lo>0:return 1
            if hi<0:return -1
            m=(u+l)/2
            if 2*m**3<1:l=m
            else:u=m
    def __lt__(self,b):
        return (self-C.get(b)).sign()<0


a=C(0,1); b4=1-a*Q(1,2); h=b4**3
Z=(C(0),C(0))
word=(0,1,0,5,4,3,2,3)
v0=(C(1),C(0));v1=(-a,b4);v2=(-a,-b4)
D0=(Q(1),Q(0));D1=(Q(-1,2),Q(1));D2=(Q(-1,2),Q(-1))
def neg(x):return tuple(-t for t in x)
def plus(x,y):return tuple(t+u for t,u in zip(x,y,strict=True))
def minus(x,y):return plus(x,neg(y))
def scale(t,x):return tuple(t*u for u in x)
def dot(x,y):return sum(t*u for t,u in zip(x,y,strict=True))
u=(v0,neg(v2),v1,neg(v0),v2,neg(v1))
g=(D0,neg(D2),D1,neg(D0),D2,neg(D1))
primal=dict(zip(g,u,strict=True))


def norm_numer(x):
    """Q(a) numerator of physical ||x||_4^4; denominator is h>0."""
    x,y=(C.get(t) for t in x)
    return h*x**4+y**4


def projection(req):
    req=list(req);e,q=req[0]
    p1=next(((f,p) for f,p in req[1:] if e[0]*f[1]!=e[1]*f[0]),None)
    if p1 is None:
        z=scale(Q(q,dot(e,e)),e)
    else:
        f,p=p1;det=e[0]*f[1]-e[1]*f[0]
        z=((q*f[1]-p*e[1])/det,(e[0]*p-f[0]*q)/det)
    if any(dot(v,z)!=q for v,q in req):
        raise ValueError("incompatible exact dual projections")
    return z


def build(k,n,M):
    G0=G["build"](k,n,M)
    X={};vectors={};adj={i:(Q(0),Q(0)) for i in G0["Y"]}
    for v,w,c in G0["host_edges"]:
        diff=minus(w,v);j=next(i for i,d in enumerate(diff) if d)
        d=diff[j]
        p=(2*c,)*3+tuple((2*c+i)%6 for i in word)+((2*c+3)%6,)*3
        P=[G["shift"](scale(14,v),j,d*i) for i in range(15)]
        x=Z;X[P[0]]=x
        for i,w0 in enumerate(p):
            f=u[w0];y=g[w0]
            assert norm_numer(f)==h and dot(y,f)==1
            x=plus(x,f);X[P[i+1]]=x
            v,w=P[i],P[i+1]
            vectors[v,w]=y
            adj[v]=plus(adj[v],y);adj[w]=minus(adj[w],y)
        assert x==Z
    assert all(adj[v]==(0,0) for v in G0["permanent"])
    H=G0["leaf"];K=G0["K"]
    t=Q(1,3072*(K+1)**2);s=1/(1-t)
    base={w:minus(X[v],primal[adj[v]]) for v,w in H.items()}
    T={w:plus(scale(s,p),(t*Q(i+1,100*(len(H)+1)),0)) for i,(w,p) in enumerate(base.items())}
    assert len(set(T.values()))==len(T)
    return G0|dict(Y=X,dual=vectors,load=adj,t=t,s=s,targets=T,base=base)


def place(d,R):
    R=set(R); Y=d["Y"];E=d["spine"];L=d["leaf"]
    s=d["s"];t=d["t"];T=d["targets"]
    if not R<=T.keys() or len(R)>d["M"]:raise ValueError("selected targets outside model")
    need=d["permanent"]|{v:4 for v,w in L.items() if w in R}
    F,cut=flow(Y,E,need,d["K"])
    if F is None:raise ValueError(f"exact capacity cut {cut!r}")
    P={v:[] for v in Y}
    for (v,w),f in F.items():
        z=d["dual"][v,w]
        P[v].append((z,1+f));P[w].append((neg(z),1-f))
    Zs={v:projection(P[v]) for v in Y}
    X={v:scale(s,plus(y,scale(t,Zs[v]))) for v,y in Y.items()}
    X.update({w:T[w] if w in R else X[v] for v,w in L.items()})
    B={(v,w):norm_numer(minus(X[v],X[w])) for v,w in d["edges"]}
    assert all(n<h for n in B.values())
    return X,B


def quartic_energy_audit(edges,pins,layout,chi,local,lambda4):
    """Exact p=4 upper-bound audit, independent of folded-grid construction.
    Edges (u,v,cap,c), positive caps; capacities/coordinates/weights rational.
    local[k] need only include positive-weight vertices of k.
    """
    V=set(layout)
    X={u:tuple(map(Q,p)) for u,p in layout.items()}
    T={u:tuple(map(Q,p)) for u,p in pins.items()}
    if not T or not T.keys()<=V or set(chi)!=V:
        raise ValueError("bad vertex sets")
    N=len(next(iter(T.values())))
    R=[(min(p[i] for p in T.values()),max(p[i] for p in T.values())) for i in range(N)]
    box=sum((b-a)**4 for a,b in R)
    def in_box(p):
        return len(p)==N and all(a<=x<=b for x,(a,b) in zip(p,R,strict=True))
    if any(not in_box(p) for p in X.values()) or any(X[u]!=p for u,p in T.items()):
        raise ValueError("anchors changed or layout not in coordinate box")
    W={u:{k:Q(t) for k,t in ch.items() if t} for u,ch in chi.items()}
    P={}
    for u,ch in W.items():
        if any(t<0 for t in ch.values()) or sum(t*t for t in ch.values())!=1:
            raise ValueError("nonnegative square partition required")
        for k in ch:
            if k not in P:P[k]={}
            p=tuple(map(Q,local[k][u]))
            if not in_box(p) or (u in T and p!=T[u]):
                raise ValueError("invalid local point or pin")
            P[k][u]=p
    if set(local)!=set(P):raise ValueError("wrong patch labels")
    T0=Q(0);J=Q(0)
    t0={k:Q(0) for k in P};e0=dict(t0)
    F={u:[Q(0)]*N for u in V}
    for u,v,ell,c in edges:
        ell,c=Q(ell),Q(c)
        if u not in V or v not in V or u==v or ell<=0 or c<0:
            raise ValueError("invalid edge")
        b=minus(X[v],X[u]); r=sum(x**4 for x in b)
        if r>lambda4*ell**4 or (c and r!=lambda4*ell**4):
            raise ValueError("no active stress for claimed cap")
        T0+=c*ell**4
        J+=c*sum((W[v].get(k,0)-W[u].get(k,0))**2 for k in W[u].keys()|W[v].keys())
        for i,x in enumerate(b):
            F[v][i]+=c*x**3
            F[u][i]-=c*x**3
        for k in W[u].keys()&W[v].keys():
            m=c*(W[u][k]**2+W[v][k]**2)/2
            t0[k]+=m*ell**4
            e0[k]+=m*sum(x**4 for x in minus(P[k][v],P[k][u]))
    if not T0 or any(any(F[u]) for u in V-T.keys()):
        raise ValueError("no nonzero quartic equilibrium")
    R0=max((e0[k]/z for k,z in t0.items() if z),default=Q(0))
    err=Q(25,2)*box*J/T0
    assert lambda4<=R0+err
    return dict(lambda4=lambda4,local_ratio=R0,loss=err,variation=J,box_diameter4=box)
