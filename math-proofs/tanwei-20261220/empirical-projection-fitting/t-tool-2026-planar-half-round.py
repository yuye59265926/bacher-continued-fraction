"""Rational planar four-point simultaneous two-quantile rounding.

half_pairs(points) returns (probability, lower/upper-unordered endpoint pair)
supporting conditional convex order in every scalar projection. Exactly four
points (repeats allowed) in any ambient dimension, affine rank at most two.

round_halfgrid starts from four odd half-grid masses (or a grid law),
not an unknown fit. It takes a finite even convex h (exact rational oracle
on the nonnegative axis), rows of N empirical readings, optional trimming.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations


def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))


def cross(x,y):
    return x[0]*y[1]-x[1]*y[0]


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def affine_chart(points):
    """Find coordinate projection injective on affine hull, or reject rank 3."""
    d=len(points[0])
    D=tuple(sub(x,points[0]) for x in points[1:])
    for x,y in combinations(D,2):
        for i,j in combinations(range(d),2):
            U=(x[i],x[j])
            V=(y[i],y[j])
            det=cross(U,V)
            if not det:
                continue
            for z in D:
                W=(z[i],z[j])
                α,β=cross(W,V)/det,cross(U,W)/det
                if any(α*u+β*v!=w for u,v,w in zip(x,y,z)):
                    raise ValueError("the four points are not coplanar")
            return (i,j)
    i=next((i for i in range(d) if any(z[i] for z in D)),None)
    return () if i is None else (i,)


def hull_indices(chart):
    seen={}
    for i,x in enumerate(chart):
        seen.setdefault(x,i)
    V=sorted(seen)
    if len(V)<=1:
        return tuple(seen[x] for x in V)
    def part(V):
        seq=[]
        for x in V:
            while len(seq)>=2 and cross(sub(seq[-1],seq[-2]),sub(x,seq[-1]))<=0:
                seq.pop()
            seq.append(x)
        return seq
    cyc=part(V)[:-1]+part(reversed(V))[:-1]
    return tuple(seen[x] for x in cyc)


@dataclass(frozen=True)
class Pair:
    probability: F
    endpoints: tuple


def half_pairs(points):
    X=tuple(tuple(F(t) for t in x) for x in points)
    if len(X)!=4 or not X[0] or any(len(x)!=len(X[0]) for x in X):
        raise ValueError("need four points in a common positive ambient dimension")
    I=affine_chart(X)
    if not I:
        return (Pair(F(1),(X[0],X[0])),)
    if len(I)==1:
        i=I[0]
        z=sorted(X,key=lambda x:x[i])
        return (Pair(F(1,2),(z[0],z[2])),Pair(F(1,2),(z[1],z[3])))
    C=tuple(tuple(x[i] for i in I) for x in X)
    K=hull_indices(C)
    if len(K)==4:
        i,j,k,l=K
        return (Pair(F(1,2),(X[i],X[k])),Pair(F(1,2),(X[j],X[l])))
    if len(K)!=3:
        raise ArithmeticError("rank-two hull has at least three vertices")
    b=next(i for i in range(4) if i not in K)
    i,j,k=K
    U,V,Z=sub(C[j],C[i]),sub(C[k],C[i]),sub(C[b],C[i])
    den=cross(U,V)
    q,r=cross(Z,V)/den,cross(U,Z)/den
    W=(1-q-r,q,r)
    if min(W)<0:
        raise ArithmeticError("hull barycentrics must be nonnegative")
    out=[]
    for v,w in zip(K,W):
        if w!=1:
            cut=tuple(o-w*(a-o)/(1-w) for o,a in zip(X[b],X[v]))
            out.append(Pair((1-w)/2,(X[v],cut)))
    assert sum(m.probability for m in out)==1
    return tuple(out)


def row_check(points,mixture,axis):
    """Rational range/mean checks witnessing conditional convex order."""
    s=sorted(dot(p,axis) for p in points)
    q=[tuple(sorted(dot(p,axis) for p in z.endpoints)) for z in mixture]
    W=[z.probability for z in mixture]
    assert sum(W)==1
    assert all(s[0]<=a<=s[1] and s[2]<=b<=s[3] for a,b in q)
    assert dot(W,[x[0] for x in q])==(s[0]+s[1])/2
    assert dot(W,[x[1] for x in q])==(s[2]+s[3])/2
    return True


def packed(sites,weights):
    X={}
    for x,w in zip(sites,weights):
        if w:
            X[x]=X.get(x,F(0))+w
    return tuple(sorted(X.items()))


def row_cost(X,a,y,h):
    T=sorted((dot(a,x),w) for x,w in X)
    Y=tuple(sorted(y))
    i=j=0
    x,u=T[0]
    v=F(1,len(Y))
    z=F(0)
    while i<len(T):
        q=min(u,v)
        val=h(abs(x-Y[j]))
        if not isinstance(val,(int,F)):
            raise ValueError("cost oracle must return an exact int or Fraction")
        z+=q*val
        u-=q
        v-=q
        if not u:
            i+=1
            if i<len(T):
                x,u=T[i]
        if not v:
            j+=1
            v=F(1,len(Y))
    return z


def round_halfgrid(sites,weights,rows,N,h,keep=None):
    X=tuple(tuple(F(t) for t in x) for x in sites)
    W=tuple(F(w) for w in weights)
    if int(N)!=N or N<1 or len(X)!=4 or len(W)!=4 or min(W)<0 or sum(W)!=1:
        raise ValueError("need four labels, a probability weights vector and positive N")
    d=len(X[0])
    if not d or any(len(x)!=d for x in X):
        raise ValueError("inconsistent site dimension")
    N=int(N)
    R=tuple((tuple(F(t) for t in a),tuple(F(t) for t in y)) for a,y in rows)
    if any(len(a)!=d or len(y)!=N for a,y in R):
        raise ValueError("inconsistent row dimension or empirical size")
    if keep is None:
        keep=len(R)
    if int(keep)!=keep or not 0<=keep<=len(R):
        raise ValueError("invalid retain count")
    keep=int(keep)
    old=packed(X,W)
    def loss(L):
        T=sorted((row_cost(L,a,y,h),j) for j,(a,y) in enumerate(R))
        return sum((c for c,j in T[:keep]),F(0)),tuple(j for c,j in T[:keep])
    orig,H=loss(old)
    if all((N*w).denominator==1 for w in W):
        return old,orig,H,orig
    if any((2*N*w).denominator!=1 or (2*N*w).numerator%2==0 for w in W):
        raise ValueError("need the four odd half-grid extreme weights")
    base=tuple(w-F(1,2*N) for w in W)
    M=half_pairs(X)
    cand=tuple(packed(X+m.endpoints,base+(F(1,N),)*2) for m in M)
    # Validate the stronger comparison on one common originally optimal set.
    avg=sum(m.probability*sum(row_cost(z,*R[j],h) for j in H)
            for m,z in zip(M,cand))
    assert avg<=orig, "oracle or rank does not meet the mathematical premise"
    (val,J),Y=min((loss(z),z) for z in cand)
    return Y,val,J,orig


if __name__=="__main__":
    print(half_pairs(((0,0),(5,0),(0,4),(1,1))))
