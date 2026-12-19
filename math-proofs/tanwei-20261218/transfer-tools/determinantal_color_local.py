#!/usr/bin/env python3
"""Exact covariance and local Edgeworth certificate for determinant counts.

  python3 determinantal_color_local.py --example
  python3 determinantal_color_local.py < spec.json

The last color is omitted. Input kind "tuple" uses real rational symmetric
PSD matrices summing to identity; "graph" uses vertices and edges
[u,v,color,positive rational weight], with sorted color labels. Optional
point is an integer vector with last color omitted; lambda_lower is an
optional positive rational lower eigenvalue certificate. Output probabilities
are represented by an exact Gaussian exponent and correction multiplier,
not evaluated floating numbers. The relative error multiplies g_Sigma(0).
"""
import argparse
from fractions import Fraction as F
from itertools import product
import json
import sys
if hasattr(sys,"set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def rat(x):
    if type(x) not in (F,int,str):
        raise ValueError("exact integers and fraction strings only")
    return F(x)


def zmat(n):
    return [[F(0) for _ in range(n)] for _ in range(n)]


def eye(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def pairtr(A,B):
    return sum(A[i][j]*B[j][i] for i in range(len(A)) for j in range(len(A)))


def mul(A,B):
    cols=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col) if x and y) for col in cols] for row in A]


def psd(A):
    A=[r[:] for r in A]
    while A:
        if any(A[i][i]<0 for i in range(len(A))):
            return False
        k=next((i for i in range(len(A)) if A[i][i]>0),None)
        if k is None: return not any(v for row in A for v in row)
        ids=[i for i in range(len(A)) if i!=k]
        A=[[A[i][j]-A[i][k]*A[k][j]/A[k][k] for j in ids] for i in ids]
    return True


def inverse_det(A):
    n=len(A)
    M=[r[:]+[(F(i==j)) for j in range(n)] for i,r in enumerate(A)]
    det=F(1)
    for k in range(n):
        j=next((i for i in range(k,n) if M[i][k]),None)
        if j is None:
            return None,F(0)
        if j!=k:
            det*=-1;M[j],M[k]=M[k],M[j]
        v=M[k][k];det*=v
        M[k]=[x/v for x in M[k]]
        for i in range(n):
            if i!=k and M[i][k]:
                v=M[i][k]
                M[i]=[x-v*y for x,y in zip(M[i],M[k])]
    return [r[n:] for r in M],det


def parse(spec):
    kind=spec["kind"]
    if kind=="tuple":
        As=[[[rat(a) for a in r] for r in A] for A in spec["matrices"]]
        if not 2<=len(As)<=9:
            raise ValueError("supports 2..9 colors")
        n=len(As[0])
        if not 1<=n<=72 or any(len(M)!=n or any(len(r)!=n for r in M) for M in As):
            raise ValueError("unsupported tuple shape")
        if any(any(M[i][j]!=M[j][i] for i in range(n) for j in range(n)) or
               not psd(M) for M in As):
            raise ValueError("tuple slices must be symmetric PSD")
        if any(sum(M[i][j] for M in As)!=(i==j) for i in range(n) for j in range(n)):
            raise ValueError("tuple must sum to identity")
        return [str(i) for i in range(len(As))], As
    if kind!="graph": raise ValueError("unknown input kind")
    nv=spec["vertices"]
    if type(nv) is not int or not 2<=nv<=73:
        raise ValueError("graph vertices must be in 2..73")
    n=nv-1
    weights={}
    for u,v,c,w in spec["edges"]:
        w=rat(w)
        if (type(u) is not int or type(v) is not int or not 0<=u<nv
            or not 0<=v<nv or u==v or type(c) is not str or not c or w<=0):
            raise ValueError("invalid colored edge")
        if c not in weights: weights[c]=zmat(n)
        B=weights[c]
        if u<n: B[u][u]+=w
        if v<n: B[v][v]+=w
        if u<n and v<n:
            B[u][v]-=w;B[v][u]-=w
    colors=sorted(weights)
    if not 2<=len(colors)<=9: raise ValueError("supports 2..9 nonempty colors")
    L=[[sum(M[i][j] for M in weights.values()) for j in range(n)] for i in range(n)]
    inv,det=inverse_det(L)
    if inv is None:
        raise ValueError("graph must be connected")
    return colors,[mul(inv,weights[c]) for c in colors]


def max_tree(W):
    k=len(W)
    U=list(range(k))
    edges=[]
    for w,i,j in sorted(((W[i][j],i,j) for i in range(k) for j in range(i+1,k)
                          if W[i][j]>0),reverse=True):
        if U[i]!=U[j]:
            old,new=U[j],U[i];U=[new if c==old else c for c in U]
            edges.append((i,j,str(w)))
    return edges


def cubic(As,prod2,W,mu):
    d=len(As)-1
    P={}
    def add(e,v):
        e=tuple(sorted(e));P[e]=P.get(e,0)+v
    for i in range(d): add((i,i,i),mu[i])
    for i,j in product(range(d),repeat=2): add((i,j,j),-3*W[i][j])
    for i,j,k in product(range(d),repeat=3): add((i,j,k),2*pairtr(prod2[i][j],As[k]))
    return {e:c for e,c in P.items() if c}


def error_bound(d,L):
    C=2**d*d*(d+2)*(d+11)
    U=2**d*(2+2*d*(d+2))
    W=d*3**d*(d+1)**(d-1)
    def exp_upper(a):
        return (1+a/16)**(-16)
    return F(C)/L+U*exp_upper(L/400)+W*exp_upper(L/(1000*d**3))


def estimate(spec):
    colors,As=parse(spec)
    k=len(As);d=k-1
    mu=[tr(A) for A in As]
    W=[[pairtr(A,B) for B in As] for A in As]
    if any(a<0 for row in W for a in row):
        raise ValueError("non-PSD overlaps")
    S=[[((mu[i] if i==j else 0)-W[i][j]) for j in range(d)] for i in range(d)]
    J,det=inverse_det(S)
    vals={"colors":colors,"means":[str(a) for a in mu],
          "covariance_reduced":[list(map(str,row)) for row in S],
          "covariance_tree":max_tree(W),"det_covariance":str(det)}
    if J is None:
        vals.update(qualified=False,reason="singular reduced covariance (disconnected color graph)")
        return vals
    if "lambda_lower" in spec:
        L=rat(spec["lambda_lower"])
        if L<=0 or not psd([[v-L*(i==j) for j,v in enumerate(row)] for i,row in enumerate(S)]):
            raise ValueError("lambda_lower is not a positive spectral lower bound")
    else:
        L=1/tr(J)
        hi=min(S[i][i] for i in range(d))
        for _ in range(8):
            h=(L+hi)/2
            if psd([[v-h*(i==j) for j,v in enumerate(row)] for i,row in enumerate(S)]):
                L=h
            else:
                hi=h
    vals.update(qualified=L>=1,lambda_lower=str(L))
    if L<1:
        vals["reason"]="certified minimum covariance eigenvalue below 1; no bound emitted"
        return vals
    vals["error_multiplier_of_center_gaussian"]=str(error_bound(d,L))
    vals["gaussian_denominator_shape"]="sqrt((2*pi)^d * det_covariance)"
    if "point" not in spec:
        return vals
    m=spec["point"]
    if len(m)!=d or any(type(v) is not int for v in m):
        raise ValueError("query must be a vector of d integer counts")
    h=[a-b for a,b in zip(m,mu)]
    u=[sum(a*b for a,b in zip(row,h)) for row in J]
    prod2=[[mul(As[i],As[j]) for j in range(d)] for i in range(d)]
    P=cubic(As,prod2,W,mu)
    val=sum(a*u[i]*u[j]*u[k] for (i,j,k),a in P.items())
    con=F(0)
    for ids,a in P.items():
        for i,j in product(range(3),repeat=2):
            if i!=j:
                con+=a*J[ids[i]][ids[j]]*u[ids[3-i-j]]
    vals.update(point=m,gaussian_exp_argument=str(-sum(a*b for a,b in zip(h,u))/2),
                correction_multiplier=str(1+val/6-con/12),
                third_cumulant=[{"indices":tuple(colors[i] for i in ids),"coefficient":str(c)}
                                for ids,c in sorted(P.items())])
    return vals


def example():
    # 16 path links, each must contribute exactly one edge; its three parallel
    # colors have equal conductance. Counts are multinomial, last omitted.
    return {"kind":"graph","vertices":17,"edges":
            [[i,i+1,c,1] for i in range(16) for c in ("blue","green","red")],
            "point":[5,6]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example",action="store_true")
    args=p.parse_args()
    try:
        print(json.dumps(example() if args.example else estimate(json.load(sys.stdin)),indent=2))
    except (ValueError,KeyError,TypeError,ZeroDivisionError) as e:
        print(str(e),file=sys.stderr)
        raise SystemExit(2)
