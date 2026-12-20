"""Exact finite-order renewal examples with a nonattained refresh optimum.

For each K>=4, creates a stationary binary renewal law of exact order K
and its (K+1)-state age HMM. All entries are rational. At signed refresh
1/2 the residual is a stochastic renewal process with nonreal peripheral
poles of irrational angle, hence no finite HMM. See #571 for the proof.
JSON CLI: {"order":4,"sample":12}. Python standard library only.
"""
from fractions import Fraction as F
from functools import lru_cache
import json
import sys


def mul(A,B):
    out=[F(0)]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        for j,b in enumerate(B):out[i+j]+=a*b
    return out


def parameters(K):
    if not isinstance(K,int) or K<4:raise ValueError("order K must be >=4")
    D=mul([1,-1],[1,F(6,5),1])
    D=mul(D,[1,-F(9,10)])
    for _ in range(K-4):D=mul(D,[1,-F(1,2)])
    B=2**(K-2);a=8*B;R=F(1,64*a*B)
    return dict(order=K,D=D,B=B,a=a,R=R,r=a*R,residual_root=2*R,
                threshold=F(1,2),hinge=2*R**K*D[K])


def profiles(K):
    C=parameters(K);D=C["D"];a=C["a"];R=C["R"];r=C["r"]
    z=[F(1)];Q=[F(1)]
    P=[F(1),2*R*(D[1]+a)]
    def V(n):
        while len(z)<=n:
            j=len(z)
            z.append(-sum((D[i]*z[j-i] for i in range(1,min(K,j)+1)),F(0)))
            Q.append((2*R)**j*(a*z[j-1]-z[j]))
        return z[n]
    def residual(n):
        V(n)
        return Q[n]
    def original(n):
        while len(P)<=n:
            j=len(P);P.append(r*P[-1]+(2*R**j*D[j] if j<=K else 0))
        return P[n]
    return original,residual,V


def renewal_word(profile):
    """Word evaluator for a stationary renewal zero-run tail profile."""
    p1=1-profile(1)
    if not p1:raise ValueError("the marker has zero mass")
    @lru_cache(None)
    def prob(w):
        w=tuple(w)
        if any(a not in (0,1) for a in w):raise ValueError("use binary words")
        I=[i for i,a in enumerate(w) if a]
        if not I:return profile(len(w))
        a=I[0];x=profile(a)-profile(a+1)
        for i,j in zip(I,I[1:]):
            n=j-i-1
            x*=(profile(n)-2*profile(n+1)+profile(n+2))/p1
        n=len(w)-1-I[-1]
        return x*(profile(n)-profile(n+1))/p1
    return prob


def age_model(K):
    P0,_,_=profiles(K)
    pi=[P0(i)-P0(i+1) for i in range(K)]+[P0(K)]
    P=[]
    for i in range(K+1):
        c=(P0(i+1)-P0(i+2))/(P0(i)-P0(i+1))
        if not 0<c<1:raise ValueError("invalid profile")
        r=[F(0)]*(K+1);r[0]=1-c;r[min(i+1,K)]=c;P.append(r)
    assert sum(pi)==1 and min(pi)>0
    assert [sum(pi[i]*P[i][j] for i in range(K+1)) for j in range(K+1)]==pi
    return dict(P=P,pi=pi,labels=[1]+[0]*K)


def cubic_amplitude_ratio_squared(a,c):
    """Squared complex-amplitude / positive real residue in the cubic tie.
    a>1 and -1<c<1. Strictly >1; non-rational rotation forces negatives.
    """
    a,c=F(a),F(c)
    if not a>1 or not -1<c<1:raise ValueError("outside cubic tie domain")
    return 2*(a*a-2*a*c+1)/((1+c)*(a-1)**2)


def _cli():
    x=json.load(sys.stdin);K=x["order"];d=x.get("sample",12)
    if not isinstance(d,int) or d<0:raise ValueError("invalid length")
    p,q,_=profiles(K)
    print(json.dumps(dict(parameters=parameters(K),model=age_model(K),
                          original=[p(j) for j in range(d+1)],
                          residual=[q(j) for j in range(d+1)]),default=str))


if __name__=="__main__":
    _cli()
