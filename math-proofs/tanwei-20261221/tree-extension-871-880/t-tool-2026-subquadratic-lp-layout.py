"""Exact planar p=3/2 terminal obstruction. Field Q(r), 2r^3+3r^2+3r-1=0.
Depends on A391 and A390/A389/A387; coordinates described in #871.
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy
G=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-planar-target-all-grid-dimensions.py")))
flow=G["A"]["batch_flow"]


class C:
    __slots__=("v",)
    def __init__(self,x=0,y=0,z=0):self.v=(Q(x),Q(y),Q(z))
    @staticmethod
    def get(x):return x if isinstance(x,C) else C(x)
    def __add__(self,x):return C(*(a+b for a,b in zip(self.v,C.get(x).v,strict=True)))
    __radd__=__add__
    def __neg__(self):return C(*(-a for a in self.v))
    def __sub__(self,x):return self+-C.get(x)
    def __rsub__(self,x):return C.get(x)+-self
    def __mul__(self,x):
        if not isinstance(x,C):return C(*(Q(x)*a for a in self.v))
        y=[Q(0)]*5
        for i,a in enumerate(self.v):
            for j,b in enumerate(x.v):y[i+j]+=a*b
        for i in (4,3):
            y[i-3]+=y[i]/2
            y[i-2]-=3*y[i]/2
            y[i-1]-=3*y[i]/2
        return C(*y[:3])
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:raise ValueError("nonnegative powers only")
        p=C(1);a=self
        while n:
            if n&1:p=p*a
            a=a*a;n//=2
        return p
    def inv(self):
        if not any(self.v):raise ZeroDivisionError
        if self.v[1:]==(0,0):return C(1/self.v[0])
        A=[(self*C(*z)).v for z in ((1,0,0),(0,1,0),(0,0,1))]
        H=[[A[j][i] for j in range(3)]+[Q(int(i==0))] for i in range(3)]
        for i in range(3):
            k=next(k for k in range(i,3) if H[k][i])
            H[i],H[k]=H[k],H[i]
            q=H[i][i];H[i]=[x/q for x in H[i]]
            for j in range(3):
                if j!=i and H[j][i]:
                    q=H[j][i];H[j]=[x-q*y for x,y in zip(H[j],H[i],strict=True)]
        z=C(*(H[i][3] for i in range(3)));assert z*self==1
        return z
    def __truediv__(self,x):
        return self*x.inv() if isinstance(x,C) else self* (1/Q(x))
    def __eq__(self,x):return self.v==C.get(x).v
    def __hash__(self):
        return hash(self.v[0]) if self.v[1:]==(0,0) else hash(self.v)
    def sign(self):
        c0,c1,c2=self.v
        if not c1 and not c2:return (c0>0)-(c0<0)
        l,u=Q(1,4),Q(1,3)
        while True:
            lo=c0+c1*(l if c1>=0 else u)+c2*(l if c2>=0 else u)**2
            hi=c0+c1*(u if c1>=0 else l)+c2*(u if c2>=0 else l)**2
            if lo>0:return 1
            if hi<0:return -1
            m=(l+u)/2
            if 2*m**3+3*m*m+3*m<1:l=m
            else:u=m
    def __abs__(self):return -self if self.sign()<0 else self


R=C(0,1)
U0=(C(1),C(1));U1=(-((1+R)**2),R**2);U2=(R**2,-((1+R)**2))
F0=(C(Q(1,2)),C(Q(1,2)));F1=(-(1+R)/2,R/2);F2=(R/2,-(1+R)/2)

def plus(x,y):return tuple(a+b for a,b in zip(x,y,strict=True))
def negate(x):return tuple(-a for a in x)
def minus(x,y):return plus(x,negate(y))
def scale(t,x):return tuple(t*a for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))

U=(U0,negate(U2),U1,negate(U0),U2,negate(U1))
F=(F0,negate(F2),F1,negate(F0),F2,negate(F1))
primal=dict(zip(F,U,strict=True))
word=(0,1,0,5,4,3,2,3);zero=(C(),C())


def unit_slack(p):
    """Sign of 1-||physical p||_(3/2), using only exact field arithmetic."""
    x,y=map(C.get,p)
    a,b=abs(x)**3,abs(y)**3
    z=4-a-b
    if z.sign()<0:return -1
    return (z*z-4*a*b).sign()


def project(P):
    P=list(P);a,q=P[0]
    z=None
    for b,p in P[1:]:
        det=a[0]*b[1]-a[1]*b[0]
        if det!=0:
            inv=det.inv()
            z=(inv*(q*b[1]-p*a[1]),inv*(p*a[0]-q*b[0]))
            break
    if z is None:z=scale(q,primal[a])
    if any(dot(b,z)!=p for b,p in P):raise ValueError("inconsistent dual faces")
    return z


def build(k,n,M):
    d=G["build"](k,n,M)
    X={};g={};load={u:zero for u in d["Y"]}
    for u,v,c in d["host_edges"]:
        diff=minus(v,u);j=next(i for i,w in enumerate(diff) if w)
        W=[G["shift"](scale(14,u),j,diff[j]*i) for i in range(15)]
        angles=(2*c,)*3+tuple((i+2*c)%6 for i in word)+((2*c+3)%6,)*3
        p=zero;X[W[0]]=p
        for i,angle in enumerate(angles):
            u,v=W[i:i+2];q=F[angle]
            assert unit_slack(U[angle])==0 and dot(q,U[angle])==1
            p=plus(p,U[angle]);X[v]=p;g[u,v]=q
            load[u]=plus(load[u],q);load[v]=minus(load[v],q)
        assert p==zero
    assert all(load[v]==zero for v in d["permanent"])
    K=d["K"];t=Q(1,16384*(K+1)**2);s=1/(1-t)
    leaves={w:minus(X[v],primal[load[v]]) for v,w in d["leaf"].items()}
    P={w:plus(scale(s,p),(C(t*Q(i+1,100*(len(leaves)+1))),C(0)))
       for i,(w,p) in enumerate(leaves.items())}
    assert len(set(P.values()))==len(P)
    return d|dict(Y=X,dual=g,load=load,base_targets=leaves,targets=P,t=t,s=s)


def place(d,retained):
    S=set(retained);P=d["targets"];X=d["Y"];edges=d["spine"];L=d["leaf"]
    if not S<=P.keys() or len(S)>d["M"]:raise ValueError("unsupported retain list")
    F0,cut=flow(X,edges,d["permanent"]|{v:4 for v,w in L.items() if w in S},d["K"])
    if F0 is None:raise ValueError(f"blocking cut {cut!r}")
    asks={v:[] for v in X}
    for (v,w),f in F0.items():
        a=d["dual"][v,w];asks[v].append((a,1+f));asks[w].append((negate(a),1-f))
    z={v:project(q) for v,q in asks.items()}
    y={v:scale(d["s"],plus(p,scale(d["t"],z[v]))) for v,p in X.items()}
    y.update({w:P[w] if w in S else y[v] for v,w in L.items()})
    assert all(unit_slack(minus(y[v],y[w]))>0 for v,w in d["edges"])
    return y


def scalar_hardy_certificate(d,U):
    """Exact audit of the scalar Hardy conclusion on this unit active layout.
    Use the unscaled base geometry; B=8 bounds distance from the origin.
    """
    P=d["targets"];V=d["Y"].keys()|P.keys()
    if set(U)!=V or any(U[v] for v in P):raise ValueError("U must vanish on fixed leaves")
    A=sum(U[v]**2+U[w]**2 for v,w in d["edges"])
    B=sum((U[v]-U[w])**2 for v,w in d["edges"])
    # The base stress is used before perturbation: every active edge exactly 1.
    assert A<=8*64*B
    return A,B
