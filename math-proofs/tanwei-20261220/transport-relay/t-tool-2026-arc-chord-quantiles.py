"""Exact W2 on nonobtuse rational polygonal arcs with histogram arclength base.

Vertices must have rational coordinates AND rational edge lengths.
All unit tangent pairs must have nonnegative dot products. Densities
and atom coordinates below are in arclength, not physical coordinates.
Only the polygonal exact cost is implemented, not general curve fitting.
"""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt


def dot(u,v):
    return sum((a*b for a,b in zip(u,v)),F(0))


def vec(u,v):
    return tuple(a-b for a,b in zip(u,v))


def sqrtq(x):
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a!=x.numerator or b*b!=x.denominator:
        raise ValueError("each edge must have rational Euclidean length")
    return F(a,b)


def chart(vertices):
    X=tuple(tuple(map(F,x)) for x in vertices)
    if len(X)<2 or not X[0] or any(len(x)!=len(X[0]) for x in X):
        raise ValueError("need at least two vertices in common dimension")
    S=[F(0)]
    T=[]
    for x,y in zip(X,X[1:]):
        v=vec(y,x)
        r=sqrtq(dot(v,v))
        if not r:
            raise ValueError("zero-length edge")
        S.append(S[-1]+r)
        T.append(tuple(z/r for z in v))
    if any(dot(a,b)<0 for a,b in combinations(T,2)):
        raise ValueError("nonobtuse Monge tangent condition fails")
    return X,tuple(S),tuple(T)


def atoms(data,L):
    B={}
    for x,w in data:
        x,w=F(x),F(w)
        if not 0<=x<=L or w<0:
            raise ValueError("invalid arclength atom")
        if w:
            B[x]=B.get(x,F(0))+w
    return B


def blocks(data,L):
    B=tuple(tuple(map(F,r))for r in data)
    if any(not(0<=a<b<=L) or f<0 for a,b,f in B):
        raise ValueError("invalid arclength density blocks")
    return B


def pieces(C,B,J):
    X,S,T=C
    P=sorted(set(S)|set(J)|{x for a,b,f in B for x in (a,b)})
    z=F(0)
    out=[]
    for i,a in enumerate(P):
        j=max(k for k in range(len(T)) if S[k]<=a)
        if J.get(a):
            w=J[a]
            y=tuple(x+d*(a-S[j])for x,d in zip(X[j],T[j]))
            out.append((z,z+w,(F(0),a),(F(0),)*len(y),y))
            z+=w
        if i+1<len(P):
            b=P[i+1]
            f=sum((w for l,u,w in B if l<=a and b<=u),F(0))
            if f:
                w=f*(b-a)
                k,l=1/f,a-z/f
                U=tuple(k*d for d in T[j])
                V=tuple(x+d*(l-S[j])for x,d in zip(X[j],T[j]))
                out.append((z,z+w,(k,l),U,V))
                z+=w
    if z!=1:
        raise ValueError("mixed law is not a probability")
    return out


def integral_square(a,b,k,l):
    return k*k*(b**3-a**3)/3+k*l*(b*b-a*a)+l*l*(b-a)


def distances(vertices,density,base_atoms,mu,nu,t):
    """Return exact (arclength W2^2, ambient W2^2, difference)."""
    C=chart(vertices)
    L=C[1][-1]
    t=F(t)
    if not 0<=t<=1:
        raise ValueError("need 0<=t<=1")
    B=blocks(density,L)
    P,U,V=(atoms(r,L)for r in (base_atoms,mu,nu))
    if (sum((b-a)*f for a,b,f in B)+sum(P.values())!=1 or
        sum(U.values())!=1 or sum(V.values())!=1):
        raise ValueError("inputs must be probability laws")
    B=tuple((a,b,(1-t)*f)for a,b,f in B)
    def join(R):
        return {x:(1-t)*P.get(x,0)+t*R.get(x,0)for x in set(P)|set(R)}
    P0,P1=pieces(C,B,join(U)),pieces(C,B,join(V))
    i=j=0
    I=E=F(0)
    while i<len(P0) and j<len(P1):
        a,b,s,U,V=P0[i]
        c,d,t,X,Y=P1[j]
        lo,hi=max(a,c),min(b,d)
        if hi>lo:
            I+=integral_square(lo,hi,s[0]-t[0],s[1]-t[1])
            E+=sum(integral_square(lo,hi,k,l)for k,l in zip(vec(U,X),vec(V,Y)))
        if b<=d:i+=1
        if d<=b:j+=1
    return I,E,I-E


def corner_separation(mu,nu,c):
    c=F(c)
    M=tuple((F(x),F(w))for x,w in mu)
    N=tuple((F(x),F(w))for x,w in nu)
    ml=sum((w for x,w in M if x<c),F(0))
    mu=sum((w for x,w in M if x<=c),F(0))
    nl=sum((w for x,w in N if x<c),F(0))
    nu=sum((w for x,w in N if x<=c),F(0))
    return max(F(0),ml-nu,nl-mu)


def cubic_coefficient(fleft,fright,cosine,separation=1):
    l,r,c,d=map(F,(fleft,fright,cosine,separation))
    if min(l,r)<=0 or not 0<=c<=1 or not 0<=d<=1:
        raise ValueError("need positive side densities, nonobtuse angle and probability gap")
    return (1-c)*d**3/(3*l*r)


if __name__=="__main__":
    print(distances(((0,0),(1,0),(1,1)),((0,2,F(1,2)),),(),
                    ((0,1),),((2,1),),F(1,10)))
