#!/usr/bin/env python3
"""Exact mixed-discriminant and colored-tree central-mass lower certificates.

  python3 mixed_discriminant_slack.py --example
  python3 mixed_discriminant_slack.py < input.json

input.kind == 'tuple': matrices is n real symmetric rational n x n PSD matrices
(traces one, sum identity). input.kind == 'graph': vertices is a positive int
>=2, and edges is a list of [u,v,color,weight]; labels are 0-based; color is a
string, weight a positive rational. All graph color means must be integers.
'compute_exact': true optionally evaluates a small coefficient. Rational
quantities accept integers or strings such as "3/8"; floats are rejected.
Output lower bounds use exp(x) >= 1+x; log_gain_lower is the stronger exponent.
"""
import argparse
from fractions import Fraction as F
from itertools import product
from math import comb,factorial,prod
import json
import sys


def rat(x):
    if type(x) not in (F,int,str):
        raise ValueError("rational values must be integers or strings")
    return F(x)


def zero(n):
    return [[F(0) for _ in range(n)] for _ in range(n)]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def mul(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]


def linear(A,coeff):
    n=len(A[0])
    return [[sum(s*M[i][j] for s,M in zip(coeff,A)) for j in range(n)] for i in range(n)]


def psd(A):
    A=[row[:] for row in A]
    while A:
        if any(A[i][i]<0 for i in range(len(A))):
            return False
        k=next((i for i in range(len(A)) if A[i][i]>0),None)
        if k is None:
            return not any(x for row in A for x in row)
        idx=[i for i in range(len(A)) if i!=k]
        A=[[A[i][j]-A[i][k]*A[k][j]/A[k][k] for j in idx] for i in idx]
    return True


def det(A):
    A=[row[:] for row in A]
    out=F(1);n=len(A)
    for k in range(n):
        i=next((i for i in range(k,n) if A[i][k]),None)
        if i is None:
            return F(0)
        if i!=k:
            A[k],A[i]=A[i],A[k];out=-out
        p=A[k][k];out*=p
        for i in range(k+1,n):
            a=A[i][k]/p
            A[i][k]=F(0)
            for j in range(k+1,n):
                A[i][j]-=a*A[k][j]
    return out


def inverse(A):
    n=len(A)
    R=[row[:]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for k in range(n):
        j=next((j for j in range(k,n) if R[j][k]),None)
        if j is None:
            raise ValueError("singular matrix (graph must be connected)")
        R[j],R[k]=R[k],R[j]
        p=R[k][k];R[k]=[a/p for a in R[k]]
        for i in range(n):
            if i!=k and R[i][k]:
                a=R[i][k]
                R[i]=[u-a*v for u,v in zip(R[i],R[k])]
    return [row[n:] for row in R]


def coeff_group(A,counts):
    if prod(c+1 for c in counts)>32768 or len(A[0])>18:
        raise ValueError("optional exact coefficient exceeds engineering cap")
    S=F(0);n=sum(counts)
    for k in product(*(range(c+1) for c in counts)):
        w=(-1)**(n-sum(k))*prod(comb(a,b) for a,b in zip(counts,k))
        S+=w*det(linear(A,k))
    return S/prod(factorial(c) for c in counts)


def bundle(base,D2,what):
    D=max(D2)
    return {"kind":what,"class_squared_deviations":[str(s) for s in D2],
            "max_squared_deviation":str(D),"classical_lower":str(base),
            "log_gain_lower":str(D/17),"rational_improved_lower":str(base*(1+D/17))}


def tuple_bound(spec):
    n=len(spec["matrices"])
    if not 1<=n<=80:
        raise ValueError("supported: 1..80 matrices")
    A=[[[rat(x) for x in row] for row in M] for M in spec["matrices"]]
    if any(len(M)!=n or any(len(row)!=n for row in M) for M in A):
        raise ValueError("wrong matrix sizes")
    if any(any(M[i][j]!=M[j][i] for i in range(n) for j in range(n)) or
           trace(M)!=1 or not psd(M) for M in A):
        raise ValueError("each matrix must be symmetric PSD with trace one")
    S=linear(A,[1]*n)
    if any(S[i][j]!=(i==j) for i in range(n) for j in range(n)):
        raise ValueError("matrices must sum to identity")
    D2=[sum((M[i][j]-F(int(i==j),n))**2 for i in range(n) for j in range(n))
        for M in A]
    out=bundle(F(factorial(n),n**n),D2,"mixed_coefficient_(not_divided_by_factorial)")
    if spec.get("compute_exact",False):
        value=coeff_group(A,[1]*n)
        out["actual"]=str(value)
        out["actual_normalized_MD"]=str(value/factorial(n))
    return out


def graph_data(spec):
    count=spec["vertices"]
    if type(count) is not int or not 2<=count<=81:
        raise ValueError("supported: 2..81 graph vertices")
    r=count-1; by={}
    for u,v,c,a in spec["edges"]:
        a=rat(a)
        if (type(u) is not int or type(v) is not int or not 0<=u<count
            or not 0<=v<count or u==v or type(c) is not str or not c or not a>0):
            raise ValueError("bad colored edge")
        if c not in by:
            by[c]=zero(r)
        L=by[c]
        if u<r:
            L[u][u]+=a
        if v<r:
            L[v][v]+=a
        if max(u,v)<r:
            L[u][v]-=a;L[v][u]-=a
    colors=sorted(by)
    if not colors:
        raise ValueError("at least one edge required")
    return colors,[by[c] for c in colors]


def graph_bound(spec):
    colors,Ls=graph_data(spec)
    r=len(Ls[0]);L=linear(Ls,[1]*len(Ls));J=inverse(L)
    N=[mul(J,X) for X in Ls]
    a=[trace(X) for X in N]
    if not all(x>0 and x.denominator==1 for x in a):
        raise ValueError("all color means must be positive integers: "+str(list(map(str,a))))
    alpha=[int(x) for x in a]
    V=[m-trace(mul(X,X)) for m,X in zip(alpha,N)]
    D2=[(m*(1-F(m,r))-v)/m**2 for m,v in zip(alpha,V)]
    base=F(factorial(r),prod(factorial(m) for m in alpha))*prod(F(m,r)**m for m in alpha)
    out=bundle(base,D2,"joint_point_probability")
    out.update(colors=colors,integer_means=alpha,variances=list(map(str,V)))
    if spec.get("compute_exact",False):
        out["actual"]=str(coeff_group(Ls,alpha)/det(L))
    return out


def solve(spec):
    if spec["kind"]=="tuple":
        return tuple_bound(spec)
    elif spec["kind"]=="graph":
        return graph_bound(spec)
    raise ValueError("unknown kind")


def example():
    return {"kind":"graph","vertices":5,"compute_exact":True,
            "edges":[[i,j,"red" if min(j-i,5-j+i)==1 else "blue",1]
                     for i in range(5) for j in range(i+1,5)]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example",action="store_true")
    args=p.parse_args()
    try:
        print(json.dumps(example() if args.example else solve(json.load(sys.stdin)),indent=2))
    except (KeyError,ValueError,TypeError,ZeroDivisionError) as e:
        print(str(e),file=sys.stderr)
        raise SystemExit(2)
