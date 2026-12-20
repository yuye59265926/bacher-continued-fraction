"""Pair-feature lift of a feasible DNN-refresh certificate to an actual HMM.

Input exact symmetric triple tables, positive pair margins, label-coordinate
floors and t<1. Tests nonnegative shifted covariance entries and the block
floor products. Builds a stationary, generally irreversible HMM on <=2m^2
states, with P >= t * 1*pi and exactly the canonical order-two observation law.
Input triple slices must be symmetric, but no original hidden model is needed.

    python pair_feature_refresh.py demo
    python pair_feature_refresh.py json data.json

JSON keys triples, floors, t. Use integers or rational strings.
The demo also gives the C5 de-refresh period and rational reversible bound.
No third-party dependency.
"""
from fractions import Fraction as Q
from itertools import product
from argparse import ArgumentParser
import json


def mm(A,B):
    return tuple(tuple(sum(x*y for x,y in zip(a,b)) for b in zip(*B)) for a in A)


def prepare(D,L,t):
    D=tuple(tuple(tuple(map(Q,row)) for row in B) for B in D)
    L=tuple(tuple(map(Q,r)) for r in L)
    m=len(D)
    t=Q(t)
    if not m or len(L)!=m or not 0<=t<1 or any(len(r)!=m or min(r)<0 for r in L):
        raise ValueError("bad floors or refresh fraction")
    if any(len(B)!=m or any(len(row)!=m or min(row)<0 for row in B)
           or any(B[i][j]!=B[j][i] for i,j in product(range(m),repeat=2)) for B in D):
        raise ValueError("need symmetric nonnegative triple slices")
    p=tuple(tuple(sum(row) for row in B) for B in D)
    if sum(map(sum,p))!=1 or any(p[a][b]<=0 or p[a][b]!=p[b][a]
                                for a,b in product(range(m),repeat=2)):
        raise ValueError("need positive normalized symmetric pair masses")
    mass=tuple(sum(row) for row in p)
    mu=tuple(tuple(x/s for x in row) for s,row in zip(mass,p))
    cov=tuple(tuple(tuple(D[a][i][j]/mass[a]-mu[a][i]*mu[a][j] for j in range(m))
                    for i in range(m)) for a in range(m))
    d=tuple(tuple(v-z for v,z in zip(row,f)) for row,f in zip(mu,L))
    G=tuple(tuple(tuple(cov[a][i][j]+d[a][i]*d[a][j] for j in range(m))
                    for i in range(m)) for a in range(m))
    if any(min(row)<0 for row in d) or any(min(row)<0 for B in G for row in B):
        raise ValueError("negative residual mean or shifted matrix entry")
    if any(L[a][b]*L[b][a]<t*p[a][b] for a,b in product(range(m),repeat=2)):
        raise ValueError("block product below t")
    return dict(triples=D,p=p,mass=mass,slack=d,shifted=G,floors=L,t=t)


def features(B):
    m=len(B["p"]); p,L,d,G,mu,t=(B[k] for k in ("p","floors","slack","shifted","mass","t"))
    def K(a,b):
        f=L[a][b];g=L[b][a];q=p[a][b]
        return (((f*g/q-t)/(1-t),f/(q*(1-t))),
                (g/(q*(1-t)),1/(q*(1-t))))
    def C(a,b,c):
        return ((mu[b],mu[b]*d[b][c]),(mu[b]*d[b][a],mu[b]*G[b][a][c]))
    K0={(a,b):K(a,b) for a,b in product(range(m),repeat=2)}
    K1={(a,b,c):mm(C(a,b,c),K0[b,c]) for a,b,c in product(range(m),repeat=3)}
    h={(a,b):(mu[b],mu[b]*d[b][a]) for a,b in product(range(m),repeat=2)}
    w={(a,b):mm(((mu[a],mu[a]*d[a][b]),),K0[a,b])[0]
       for a,b in product(range(m),repeat=2)}
    for a,b,j in product(range(m),range(m),range(2)):
        if sum(K1[a,b,c][j][k]*h[b,c][k] for c,k in product(range(m),range(2)))!=h[a,b][j]:
            raise ArithmeticError("right normalizer identity failed")
        if sum(w[c,a][k]*K1[c,a,b][k][j] for c,k in product(range(m),range(2)))!=w[a,b][j]:
            raise ArithmeticError("left stationarity identity failed")
    return K1,h,w


def lift(D,L,t):
    B=prepare(D,L,t)
    t=B["t"]
    m=len(B["p"])
    bridge,h,w=features(B)
    S=tuple((a,b,j) for a,b,j in product(range(m),range(m),range(2)) if h[a,b][j]*w[a,b][j]>0)
    pi=tuple(h[a,b][j]*w[a,b][j] for a,b,j in S)
    R=tuple(tuple(bridge[a,b,c][j][k]*h[b,c][k]/h[a,b][j] if b==i else Q(0)
                  for i,c,k in S) for a,b,j in S)
    if sum(pi)!=1 or any(sum(r)!=1 or min(r)<0 for r in R):
        raise ArithmeticError("stationary state deletion failed")
    if any(sum(pi[i]*R[i][j] for i in range(len(pi)))!=q for j,q in enumerate(pi)):
        raise ArithmeticError("lift did not preserve stationarity")
    P=tuple(tuple((1-t)*v+t*q for v,q in zip(row,pi)) for row in R)
    return dict(P=P,residual=R,pi=pi,labels=tuple(b for a,b,j in S),states=S,
                target_triples=B["triples"],floors=B["floors"],t=t)


def five_cycle_data():
    m=5;u=Q(1,5);d=Q(1,25);c=Q(1,275)
    S=tuple(tuple(Q(1) if i==j else Q(3,5) if (i-j)%m in (1,4) else Q(0)
                  for j in range(m)) for i in range(m))
    C=tuple(tuple(c*(x-Q(11,25)) for x in row) for row in S)
    D=(tuple(tuple(u*(u*u+x) for x in row) for row in C),)*m
    L=((u-d,)*m,)*m
    return D,L,Q(16,25)


def five_cycle_word(t,cap=10000):
    """Exact signed unnormalized periodic witness, if detected within cap."""
    t=Q(t)
    a=Q(16,25)
    d=Q(1,25);p=Q(1,5);q=Q(4,25)
    if not 0<=t<1 or cap<2:
        raise ValueError("bad t or length cap")
    K=((a-t,q/d),(q/d,1/d))
    C=((p,p*d),(p*d,Q(0)))
    M=mm(K,C)
    start=((p,p*d),)
    end=mm(K,((p,),(p*d,)))
    for n in range(2,cap+1):
        v=mm(start,end)[0][0]
        if v<0:
            return dict(length=n,word=tuple(i%5 for i in range(n)),weight=v,
                        period=M)
        start=mm(start,M)
    return dict(length=None,weight=None,period=M,cap=cap)


def reversible_gap_constants():
    U=Q(5);eps=Q(1,500)
    if not (2*U*U*eps<Q(1,9) and 2*Q(4,3)**2*eps<Q(17,200)**2 and
            (1+eps/5)**10-1<Q(13,200)**2 and
            Q(17,200)+Q(217,200)*Q(13,200)<Q(5,32) and
            5+10*Q(5,32)+25*Q(5,32)**2<Q(80,11)):
        raise ArithmeticError("Horn gap constants failed")
    return dict(unrestricted=Q(16,25),reversible_upper=(Q(4,5)-Q(1,62500))**2,
                reversible_lower_squared_expression="(1-4/(5*sqrt(11)))^2")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("demo","json"))
    p.add_argument("file",nargs="?")
    a=p.parse_args()
    try:
        if a.mode=="demo" and a.file is None:
            D,L,t=five_cycle_data()
            M=lift(D,L,t)
            W=five_cycle_word(t+Q(1,10000))
            out=dict(states=len(M["pi"]),rates=reversible_gap_constants(),witness=W)
        elif a.mode=="json" and a.file is not None:
            with open(a.file,encoding="utf-8") as fd:
                data=json.load(fd,parse_float=str)
            out=lift(data["triples"],data["floors"],data["t"])
        else:
            raise ValueError("use demo without a file or json with one file")
        print(json.dumps(out,default=str))
    except (ValueError,TypeError,KeyError,OSError) as e:
        p.error(str(e))


if __name__=="__main__":
    main()
