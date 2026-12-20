"""Finite certificate compiler for nonnegative de-refreshed order-two laws.

Triples D[b][a][c] are the probabilities of a,b,c; stationary positive pair
margins are checked. Observed reversal is NOT required. Each signed
pair mode (a,b) has dimension two. Provide per-mode ray columns and
lineality columns, each a length-two vector, total independent columns <=2.
The checker verifies nonnegative quotient maps and compiles a true
stationary HMM with <=2 states per pair. It does not search for bases,
run real quantifier elimination, or infer positivity from a finite window.

    python pair_cone_certificate.py demo
    python pair_cone_certificate.py json data.json

JSON keys triples, t, rays, nulls; modes ordered a*m+b. Integers or rational
strings. Python standard library only.
"""
from fractions import Fraction as Q
from itertools import product
from argparse import ArgumentParser
import json


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mv(A,x):
    return tuple(dot(row,x) for row in A)


def signed_pairs(D,t):
    """Return pair prefix rows w, suffix columns h, and sparse 2x2 transfers B."""
    D=tuple(tuple(tuple(map(Q,r)) for r in A) for A in D)
    t=Q(t)
    m=len(D)
    if not m or not 0<=t<1 or any(len(A)!=m or any(len(r)!=m or min(r)<0 for r in A) for A in D):
        raise ValueError("invalid word table or t")
    p=tuple(tuple(sum(D[b][a]) for b in range(m)) for a in range(m))
    if (sum(map(sum,p))!=1 or any(x<=0 for row in p for x in row) or
        any(sum(D[b][a][c] for a in range(m))!=p[b][c] for b,c in product(range(m),repeat=2))):
        raise ValueError("need strictly positive stationary pair marginals")
    mass=tuple(map(sum,p))
    w=tuple((-t*mass[a]/(1-t),1/(1-t)) for a,b in product(range(m),repeat=2))
    h=tuple((mass[b],p[a][b]) for a,b in product(range(m),repeat=2))
    B={}
    for a,b,c in product(range(m),repeat=3):
        B[a*m+b,b*m+c]=((-t*mass[b]/(1-t),1/(1-t)),
                         (-t*p[a][b]/(1-t),D[b][a][c]/(p[b][c]*(1-t))))
    return dict(m=m,w=w,h=h,transfers=B,t=t,pairs=p,triples=D)


def _coords(cols,r):
    if len(cols)==0:
        if any(r):
            raise ValueError("vector outside claimed cone span")
        return ()
    if len(cols)==1:
        x=cols[0]
        i=next((j for j in range(2) if x[j]),None)
        if i is None:
            raise ValueError("zero basis column")
        a=r[i]/x[i]
        if tuple(a*v for v in x)!=tuple(r):
            raise ValueError("vector outside claimed cone span")
        return (a,)
    x,y=cols
    d=x[0]*y[1]-x[1]*y[0]
    if not d:
        raise ValueError("dependent rays/nulls")
    return ((r[0]*y[1]-r[1]*y[0])/d,(x[0]*r[1]-x[1]*r[0])/d)


def compile_cones(D,t,rays,nulls=None):
    S=signed_pairs(D,t)
    m,w,h,B,t=(S[k] for k in ("m","w","h","transfers","t"))
    s=m*m
    R=tuple(tuple(tuple(map(Q,x)) for x in fs) for fs in rays)
    N=((),)*s if nulls is None else tuple(tuple(tuple(map(Q,x)) for x in fs) for fs in nulls)
    if len(R)!=s or len(N)!=s:
        raise ValueError("need rays and nulls for every ordered pair")
    W=tuple(R[i]+N[i] for i in range(s))
    if any(len(cols)>2 or any(len(r)!=2 for r in cols) for cols in W):
        raise ValueError("each local basis has dimension at most two")
    nr=tuple(map(len,R))
    eta=[];xi=[]
    for i in range(s):
        e=_coords(W[i],h[i])[:nr[i]]
        v=tuple(dot(w[i],x) for x in R[i])
        if any(x<0 for x in e+v) or any(dot(w[i],x) for x in N[i]):
            raise ValueError("terminal or observer is not positive on the certified quotient")
        eta.append(e);xi.append(v)
    M={}
    for (i,j),A in B.items():
        C=tuple(_coords(W[i],mv(A,x))[:nr[i]] for x in R[j])
        if any(any(v<0 for v in r) for r in C):
            raise ValueError("transition does not preserve the certified cone")
        if any(any(_coords(W[i],mv(A,x))[:nr[i]]) for x in N[j]):
            raise ValueError("null subspace is not carried into the predecessor nulls")
        M[i,j]=tuple(tuple(row[k] for row in C) for k in range(nr[i]))
    X0=tuple((i,k) for i in range(s) for k in range(nr[i]))
    for i,k in X0:
        if sum(M[i,j][k][l]*eta[j][l] for j,l in X0 if (i,j) in M)!=eta[i][k]:
            raise ArithmeticError("terminal harmonic identity failed")
        if sum(xi[j][l]*M[j,i][l][k] for j,l in X0 if (j,i) in M)!=xi[i][k]:
            raise ArithmeticError("left stationarity identity failed")
    X=tuple((i,k) for i,k in X0 if eta[i][k]*xi[i][k]>0)
    pi=tuple(eta[i][k]*xi[i][k] for i,k in X)
    Qp=tuple(tuple(M[i,j][k][l]*eta[j][l]/eta[i][k] if (i,j) in M else Q(0)
                   for j,l in X) for i,k in X)
    if sum(pi)!=1 or any(sum(row)!=1 or min(row)<0 for row in Qp):
        raise ArithmeticError("state deletion or normalization failed")
    if any(sum(pi[i]*Qp[i][j] for i in range(len(pi)))!=q for j,q in enumerate(pi)):
        raise ArithmeticError("stationarity failed")
    P=tuple(tuple((1-t)*p+t*q for p,q in zip(row,pi)) for row in Qp)
    return dict(P=P,pi=pi,labels=tuple(i%m for i,k in X),residual=Qp,
                modes=tuple((i//m,i%m,k) for i,k in X),t=t)


def from_floors(D,t,L):
    L=tuple(tuple(map(Q,row)) for row in L)
    m=len(L)
    rays=tuple(((Q(1),L[b][a]),(Q(0),Q(1))) for a,b in product(range(m),repeat=2))
    return compile_cones(D,t,rays)


def demo():
    D=(((Q(1,8),Q(1,8)),)*2,)*2
    f=Q(3,4)
    S=signed_pairs(D,f)
    R=tuple((S["h"][i],) for i in range(4))
    N=tuple(((Q(1),f/2),) for _ in range(4))
    return compile_cones(D,f,R,N)


def planar_inputs(D,t):
    """Generic signed block model for A76's exact *finite* sign checker."""
    S=signed_pairs(D,t)
    n=S["m"]**2
    zero=((Q(0),Q(0)),)*2
    T=tuple(tuple(S["transfers"].get((i,j),zero) for j in range(n)) for i in range(n))
    return T,S["w"],S["h"]


def labels_of_path(m,W):
    if not W:
        raise ValueError("empty pair path")
    a,b=divmod(W[0],m)
    out=[a,b]
    for k in W[1:]:
        a,b=divmod(k,m)
        if a!=out[-1]:
            raise ValueError("pair path does not overlap")
        out.append(b)
    return tuple(out)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("demo","json"))
    p.add_argument("file",nargs="?")
    a=p.parse_args()
    try:
        if a.mode=="demo" and a.file is None:
            out=demo()
        elif a.mode=="json" and a.file is not None:
            with open(a.file,encoding="utf-8") as fd:
                data=json.load(fd,parse_float=str)
            out=compile_cones(data["triples"],data["t"],data["rays"],data.get("nulls"))
        else:
            raise ValueError("use demo without a file, or json with one file")
        print(json.dumps(out,default=str))
    except (ValueError,TypeError,KeyError,OSError,ArithmeticError) as e:
        p.error(str(e))


if __name__=="__main__":
    main()
