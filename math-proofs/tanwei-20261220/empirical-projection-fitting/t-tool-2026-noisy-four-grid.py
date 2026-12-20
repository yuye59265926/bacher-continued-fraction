"""Exact empirical W2 mirror rounding and binary-anchor certificate.

Rows are (axis, N equal-count readings[, weight]). All inputs rational.
Mirrors start from a known four-site half-grid law, not an unknown fit.
Anchor enumeration is exponential, designed for small binary examples.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product


def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))


def law(sites,weights):
    z={}
    X=tuple(sites)
    W=tuple(weights)
    if len(X)!=len(W) or not X:
        raise ValueError("need one mass per site")
    for p,w in zip(X,W):
        p=tuple(F(v) for v in p)
        w=F(w)
        if len(p)!=len(X[0]) or w<0:
            raise ValueError("inconsistent site dimension or negative mass")
        if w:
            z[p]=z.get(p,F(0))+w
    if sum(z.values())!=1:
        raise ValueError("masses must total 1")
    return tuple(sorted(z.items()))


def read_rows(readouts,N,d):
    if int(N)!=N or N<1:
        raise ValueError("N must be a positive integer")
    out=[]
    for row in readouts:
        if len(row)==2:
            a,y=row
            p=F(1)
        elif len(row)==3:
            a,y,p=row
        else:
            raise ValueError("use (axis, readings[, coefficient])")
        a=tuple(F(x) for x in a)
        y=tuple(sorted(F(x) for x in y))
        p=F(p)
        if len(a)!=d or not any(a) or len(y)!=N or p<0:
            raise ValueError("wrong dimension, sample count or coefficient")
        out.append((a,y,p))
    return tuple(out)


def w2_empirical(projected,readings):
    P=sorted((F(z),F(w)) for z,w in projected if w)
    Y=tuple(sorted(F(v) for v in readings))
    if not P or not Y or sum(w for z,w in P)!=1 or min(w for z,w in P)<0:
        raise ValueError("need two probability laws")
    i=j=0
    x,u=P[0]
    v=F(1,len(Y))
    s=F(0)
    while i<len(P) and j<len(Y):
        q=min(u,v)
        s+=q*(x-Y[j])**2
        u-=q
        v-=q
        if not u:
            i+=1
            if i<len(P):
                x,u=P[i]
        if not v:
            j+=1
            v=F(1,len(Y))
    return s


def loss(X,rows,keep=None):
    R=sorted((p*w2_empirical([(dot(a,x),w) for x,w in X],y),j)
             for j,(a,y,p) in enumerate(rows))
    if keep is None:
        keep=len(R)
    if not (0<=keep<=len(R)):
        raise ValueError("keep out of range")
    return sum((u for u,j in R[:keep]),F(0)),tuple(sorted(j for u,j in R[:keep]))


def mirrors(X,N):
    if int(N)!=N or N<1:
        raise ValueError("N must be a positive integer")
    if any((2*N*w).denominator!=1 for _,w in X):
        raise ValueError("weights must be on the 1/(2N) grid")
    if all((N*w).denominator==1 for _,w in X):
        return (X,)
    if len(X)!=4 or any((2*N*w).numerator%2==0 for _,w in X):
        raise ValueError("need four positive odd half-grid masses")
    N=int(N)
    d=len(X[0][0])
    M=tuple(sum(z[i] for z,w in X)/4 for i in range(d))
    out=[]
    for z,_ in X:
        y=tuple(2*m-v for m,v in zip(M,z))
        P=[x for x,w in X]+[z,y]
        Q=[F((N*w).numerator//(N*w).denominator,N) for x,w in X]+[F(1,N)]*2
        out.append(law(P,Q))
    return tuple(out)


def mirror_round(sites,weights,readouts,N,keep=None):
    X=law(sites,weights)
    R=read_rows(readouts,N,len(X[0][0]))
    base,_=loss(X,R,keep)
    choices=mirrors(X,N)
    score,Y=min((loss(y,R,keep),y) for y in choices)
    assert score[0]<=base
    return Y,score[0],score[1],base


def det(A):
    if not A:
        return F(1)
    return sum(((-1)**j*a*det(tuple(r[:j]+r[j+1:] for r in A[1:]))
                for j,a in enumerate(A[0])), F(0))


@dataclass(frozen=True)
class Separation:
    reference_aux: F
    snapped_cube_min: F | None
    free_grid_lower: F
    examined_cube_laws: int
    L2: F
    anchor_lambda: F

    @property
    def gap(self):
        return self.free_grid_lower-self.reference_aux


def anchor_separation(sites,weights,readouts,N,cap,lam,L2=None):
    """Binary anchors fixed to reference marginals; readouts are auxiliaries.

    Objective is lam times coordinate anchor loss plus auxiliary row loss.
    The certified grid lower bound permits unconstrained physical sites.
    """
    X=law(sites,weights)
    d=len(X[0][0])
    R=read_rows(readouts,N,d)
    N=int(N)
    if len(X)>cap or any(z not in (0,1) for x,w in X for z in x):
        raise ValueError("reference must meet the support cap and be in the binary cube")
    lam=F(lam)
    if lam<=0 or int(cap)!=cap or cap<1:
        raise ValueError("need positive anchor weight and support cap")
    p=tuple(N*sum(x[j]*w for x,w in X) for j in range(d))
    if any(v.denominator!=1 for v in p):
        raise ValueError("binary marginals must be on the 1/N grid")
    G=tuple(tuple(sum((wt*a[i]*a[j] for a,y,wt in R),F(0))
                  for j in range(d)) for i in range(d))
    if L2 is None:
        L2=max(sum(abs(v) for v in r) for r in G)
    L2=F(L2)
    if L2<0:
        raise ValueError("L2 must be nonnegative")
    for n in range(1,d+1):
        for I in combinations(range(d),n):
            if det(tuple(tuple(L2*(i==j)-G[i][j] for j in I) for i in I))<0:
                raise ValueError("L2 fails the PSD upper-bound test")
    V=tuple(product((0,1),repeat=d))
    cube=[]
    for z in combinations_with_replacement(range(len(V)),N):
        if len(set(z))>cap or tuple(sum(V[i][j] for i in z) for j in range(d))!=p:
            continue
        Y=law([V[i] for i in z],(F(1,N),)*N)
        cube.append(loss(Y,R)[0])
    A=loss(X,R)[0]
    if not cube:
        return Separation(A,None,lam/(4*N),0,L2,lam)
    C=min(cube)
    bound=min(lam/(4*N),lam*C/(lam+L2))
    return Separation(A,C,bound,len(cube),L2,lam)


def example():
    X=((0,0,0),(0,1,1),(1,0,1),(1,1,0))
    W=tuple(F(i,10) for i in (1,3,3,3))
    R=[(tuple(1 if j!=i else -1 for j in range(3)),(0,0,0,0,2))
       for i in range(3)]
    return anchor_separation(X,W,R,5,4,25,4)


if __name__=="__main__":
    print(example())
