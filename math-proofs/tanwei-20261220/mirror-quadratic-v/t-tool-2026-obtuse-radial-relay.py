"""Exact symmetric two-ray quadratic transport with rational radial histograms.

k is the dot product of the two outward unit rays, 0<=k<1. The common
background draws either ray with probability 1/2 and a radius with
continuous full-support CDF R on [0,L]. Left and right endpoint impulses
are mixed with total weight t. Requires H(u)=R(u)-R(ku) nondecreasing.
"""
from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class Plan:
    cost: F
    inside: F
    across: F
    endpoint_cross_mass: F
    radius_pieces: tuple
    t: F
    k: F


def solve(segments,k,t):
    B=tuple(tuple(F(x) for x in p) for p in segments)
    k,t=F(k),F(t)
    if not 0<=k<1 or not 0<=t<=1:
        raise ValueError("need k in [0,1) and t in [0,1]")
    if (not B or B[0][0]!=0 or any(a>=b or f<=0 for a,b,f in B)
        or any(u!=v for (_,u,_),(v,_,_) in zip(B,B[1:])) or sum((b-a)*f for a,b,f in B)!=1):
        raise ValueError("radial density must be contiguous, positive and normalized")
    L=B[-1][1]
    U=tuple(a for a,b,f in B)+(L,)
    Q=[F(0)]
    for a,b,f in B:
        Q.append(Q[-1]+(b-a)*f)

    def cdf(x):
        for j,(a,b,f) in enumerate(B):
            if x<=b:
                return Q[j]+(x-a)*f
        raise ArithmeticError("radius out of range")

    def inv(q):
        for j,(a,b,f) in enumerate(B):
            if q<=Q[j+1]:
                return a+(q-Q[j])/f
        raise ArithmeticError("quantile out of range")

    def H(u):
        return cdf(u)-cdf(k*u)

    V=sorted(set(U)|({u/k for u in U if 0<u/k<L} if k else set()))
    if any(H(a)>H(b) for a,b in zip(V,V[1:])):
        raise ValueError("radial H(u)=R(u)-R(ku) is not nondecreasing")
    delta=1-k
    if t==1:
        return Plan(2*delta*L*L,F(0),2*delta*L*L,F(1),(),t,k)
    lam=(1-t)/2
    h=t/lam
    J=set(V)
    for a,b in zip(V,V[1:]):
        d,e=H(a),H(b)
        if d<h<e:
            J.add(a+(b-a)*(h-d)/(e-d))
    for q in Q:
        if 0<q+h<1:
            J.add(inv(q+h))
    J=sorted(J)

    def cut(u):
        return min(H(u),h)

    def stay(u):
        return inv(cdf(u)-cut(u))

    def integral2(a,b,u,v):
        return (b-a)*(u*u+u*v+v*v)/3

    intra=F(0)
    inter=F(0)
    P=[]
    for a,b in zip(J,J[1:]):
        cross=(cut(b)-cut(a))/(b-a)
        same=(cdf(b)-cdf(a))/(b-a)-cross
        x,y=stay(a),stay(b)
        assert cross>=0 and same>=0 and k*a<=x<=a and k*b<=y<=b
        assert not cross or x==k*a and y==k*b
        intra+=same*integral2(a,b,a-x,b-y)
        inter+=delta*cross*integral2(a,b,a,b)
        P.append((a,b,same,cross,x,y))
    z=stay(L)
    for a,b,f in B:
        l=max(a,z)
        if l<b:
            intra+=f*integral2(l,b,L-l,L-b)
    end=h-cut(L)
    inter+=delta*L*L*end
    return Plan(2*lam*(intra+inter),2*lam*intra,2*lam*inter,lam*end,tuple(P),t,k)


def uniform_cost(k,t,L=1):
    k,t,L=map(F,(k,t,L))
    if not 0<=k<1 or not 0<=t<=1 or L<=0:
        raise ValueError("bad radial parameters")
    delta=1-k
    if t>=delta/(2+delta):
        return L*L*(2*delta*t-delta*delta*(1-t)/3)
    return L*L*(4*t*t/(1-t)-8*t**3/(3*delta*(1-t)**2))


if __name__=="__main__":
    print(solve(((0,1,1),),F(3,5),F(1,10)))
