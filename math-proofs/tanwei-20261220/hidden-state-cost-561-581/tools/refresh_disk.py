"""Independent refresh compiler for rational disk-state process certificates.

A column state is (mass,x,y). Each T[a] is a rational 3x3 labeled map.
Its masses must sum consistently, and the sum fixes omega=(1,0,0).
compile_disk verifies a finite rational polygon certificate for refresh
after each label. Returns a stationary deterministic-emission finite HMM.
It does not decide whether an arbitrary signed process is nonnegative.
"""
from fractions import Fraction as F
from math import isqrt
import json
import sys


def _f(x):
    if isinstance(x,float):raise TypeError("use exact rationals")
    return F(x)


def _dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))


def _mv(A,x):
    return tuple(_dot(r,x) for r in A)


def polygon(N):
    """Center followed by ordered rational unit-circle samples."""
    if not isinstance(N,int) or N<1:raise ValueError("bad polygon subdivision")
    points=[(F(0),F(0))]
    layer=[(F(N*N-j*j,N*N+j*j),F(2*N*j,N*N+j*j)) for j in range(N)]
    for k in range(4):
        points.extend(layer)
        layer=[(-y,x) for x,y in layer]
    return points


def _det(u,v):
    return u[0]*v[1]-u[1]*v[0]


def barycentric(V,x):
    """Exact center-triangle decomposition for a polygon from polygon()."""
    x=tuple(map(_f,x))
    if not any(x):return {0:F(1)}
    for i in range(1,len(V)):
        j=i+1 if i+1<len(V) else 1
        u,v=V[i],V[j];d=_det(u,v)
        a,b=_det(x,v)/d,_det(u,x)/d
        if min(a,b)>=0 and a+b<=1:
            return {k:w for k,w in [(0,1-a-b),(i,a),(j,b)] if w}
    raise ValueError("normalized image outside polygon")


def _matrix(T):
    if not T or any(len(A)!=3 or any(len(r)!=3 for r in A) for A in T):
        raise ValueError("need a list of 3 by 3 labeled maps")
    T=[[list(map(_f,r)) for r in A] for A in T]
    if [sum(A[0][j] for A in T) for j in range(3)]!=[1,0,0] or [
        sum(A[j][0] for A in T) for j in range(3)]!=[1,0,0]:
        raise ValueError("total dynamics fails mass or stationarity")
    return T


def _solve(A,b):
    n=len(A);M=[list(r)+[x] for r,x in zip(A,b)];p=[]
    for j in range(n):
        i=next((i for i in range(len(p),n) if M[i][j]),None)
        if i is None:continue
        r=len(p);M[r],M[i]=M[i],M[r]
        w=M[r][j];M[r]=[x/w for x in M[r]]
        for i in range(n):
            if i!=r and M[i][j]:
                w=M[i][j];M[i]=[x-w*y for x,y in zip(M[i],M[r])]
        p.append(j)
    if any(M[i][-1] for i in range(len(p),n)):raise ArithmeticError("inconsistent")
    out=[F(0)]*n
    for i,j in enumerate(p):out[j]=M[i][-1]
    return out


def stationary_projection(Q,initial):
    """Exact Cesaro projection of a rational row mass via (I-Q)^2."""
    n=len(Q);A=[[F(i==j)-Q[i][j] for j in range(n)] for i in range(n)]
    AT=list(zip(*A))
    AA=[[_dot(row,col) for col in AT] for row in A]
    x=_solve(list(zip(*AA)),[-_dot(initial,col) for col in AT])
    pi=[v+_dot(x,col) for v,col in zip(initial,AT)]
    if min(pi)<0 or sum(pi)!=1 or any(_dot(pi,col) for col in AT):
        raise ArithmeticError("failed stationary projection")
    return pi


def regenerate(T,eta):
    """Labeled maps for positive refresh (eta>0) or signed inverse (eta<0).
    For inverse at strength t use eta=-t/(1-t).
    """
    T=_matrix(T);eta=_f(eta)
    if eta>=1:raise ValueError("require eta<1")
    return [[A[0][:]]+[[ (1-eta)*x for x in A[j]] for j in (1,2)] for A in T]


def compile_disk(T,eta,N=None):
    """If all T target the unit disk cone, automatic N always suffices."""
    eta=_f(eta)
    if not 0<eta<1:raise ValueError("need positive eta<1")
    T=regenerate(T,eta)
    if N is None:N=1+isqrt(eta.denominator//eta.numerator)
    V=polygon(N);n=len(V);m=len(T)
    B=[[[F(0)]*n for _ in V] for _ in T]
    for a,A in enumerate(T):
        for i,v in enumerate(V):
            w,x,y=_mv(A,(F(1),*v))
            if w<0 or not w and (x or y):raise ValueError("invalid image mass")
            if w:
                for j,g in barycentric(V,(x/w,y/w)).items():B[a][i][j]=w*g
    Q=[[sum(A[i][j] for A in B) for j in range(n)] for i in range(n)]
    pi=stationary_projection(Q,[F(1)]+[F(0)]*(n-1))
    assert tuple(sum(q*v[k] for q,v in zip(pi,V)) for k in (0,1))==(0,0)
    mass=[[sum(pi[i]*B[a][i][j] for i in range(n)) for j in range(n)] for a in range(m)]
    S=[(a,j) for a in range(m) for j in range(n) if mass[a][j]]
    outpi=[mass[a][j] for a,j in S]
    P=[[B[b][i][j] for b,j in S] for a,i in S]
    assert all(sum(row)==1 for row in P)
    return dict(P=P,pi=outpi,labels=[a for a,i in S],vertices=V,transfer=B)


def clock():
    """Rational positive disk representation with no finite classical HMM."""
    Z=F(0);r=F(1,2);b=F(1,4)
    return [[[r,Z,Z],[Z,r*F(3,5),-r*F(4,5)],[Z,r*F(4,5),r*F(3,5)]],
            [[b,b,Z],[b,b,Z],[Z,Z,Z]],
            [[b,-b,Z],[-b,b,Z],[Z,Z,Z]]]


def clock_model(eta=F(1,2)):
    """Strictly positive finite HMM for the clock after refresh eta."""
    eta=_f(eta)
    if not 0<eta<1:raise ValueError("need positive eta<1")
    inner=eta*F(2,3)
    N=1 if inner>=F(2,7) else None    # diamond contraction for 3/5,4/5 rotation
    R=compile_disk(clock(),inner,N)
    h=(eta-inner)/(1-inner);pi=R["pi"]
    R["P"]=[[(1-h)*x+h*y for x,y in zip(row,pi)] for row in R["P"]]
    R["certified_refresh"]=h
    return R


def _cli():
    x=json.load(sys.stdin)
    if "T" in x:R=compile_disk(x["T"],x["eta"],x.get("N"))
    else:R=clock_model(x.get("eta","1/2"))
    print(json.dumps(R,default=str))


if __name__=="__main__":
    _cli()
