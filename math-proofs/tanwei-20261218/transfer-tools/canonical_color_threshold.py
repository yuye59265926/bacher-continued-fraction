#!/usr/bin/env python3
"""Exact rational finite realization of canonical color half-threshold ranks.

  python3 canonical_color_threshold.py --example
  python3 canonical_color_threshold.py < input.json

Input: rational symmetric orthogonal projection P, contiguous coordinates
'colors' 0..k-1, and 'exclude' mutually orthonormal rational unit vectors,
each supported in one color and an eigenvector of its compression at 1/2.
For two colors these chosen excluded vectors must already be cross-orthogonal
for P; the existential basis pairing in the paper is not implemented.
Outputs rational rotated projection and exact inertia/rank witnesses.
"""
import argparse
from fractions import Fraction as F
import json
import sys
if hasattr(sys,"set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def rat(x):
    if type(x) not in (int,str,F): raise ValueError("use rational integers or strings")
    return F(x)


def ident(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]


def mul(A,B):
    C=list(zip(*B))
    return [[sum(x*y for x,y in zip(r,c) if x and y) for c in C] for r in A]


def transp(A):
    return [list(r) for r in zip(*A)]


def dot(v,w):
    return sum(a*b for a,b in zip(v,w) if a and b)


def inertia(M):
    """Return positive, negative and zero inertia via exact congruences."""
    A=[r[:] for r in M];p=n=z=0
    while A:
        d=len(A);k=next((i for i in range(d) if A[i][i]),None)
        if k is not None:
            v=A[k][k]
            if v>0:p+=1
            else:n+=1
            ids=[i for i in range(d) if i!=k]
            A=[[A[i][j]-A[i][k]*A[k][j]/v for j in ids] for i in ids]
            continue
        ij=next(((i,j) for i in range(d) for j in range(i+1,d) if A[i][j]),None)
        if ij is None:
            z+=d;break
        i,j=ij;v=A[i][j]
        ids=[k for k in range(d) if k!=i and k!=j]
        A=[[A[a][b]-(A[a][i]*A[j][b]+A[a][j]*A[i][b])/v for b in ids] for a in ids]
        p+=1;n+=1
    return p,n,z


def color_inertia(P,C,k):
    out=[]
    for i in range(k):
        ids=[j for j,c in enumerate(C) if i==c]
        out.append(inertia([[P[a][b]-F(int(a==b),2) for b in ids] for a in ids]))
    return out


def parse(spec):
    P=[[rat(a) for a in row] for row in spec["projection"]];n=len(P)
    if not 1<=n<=42 or any(len(r)!=n for r in P):
        raise ValueError("projection shape outside tool scope")
    if any(P[i][j]!=P[j][i] for i in range(n) for j in range(i)) or mul(P,P)!=P:
        raise ValueError("exact symmetric orthogonal projection required")
    C=spec["colors"]
    if len(C)!=n or any(type(a) is not int or not 0<=a<16 for a in C):
        raise ValueError("invalid colors")
    k=max(C)+1
    if not 2<=k or set(C)!=set(range(k)):
        raise ValueError("use 2..16 contiguous nonempty colors")
    vs=[];ks=[]
    for xs in spec["exclude"]:
        x=[rat(a) for a in xs]
        if len(x)!=n or dot(x,x)!=1 or any(dot(x,v) for v in vs):
            raise ValueError("excluded directions must be exact orthonormal unit vectors")
        labels={c for a,c in zip(x,C) if a}
        if len(labels)!=1:
            raise ValueError("excluded direction must be within one color")
        c=labels.pop()
        if any(dot(row,x)!=F(x[i],2) for i,row in enumerate(P) if C[i]==c):
            raise ValueError("excluded direction is not at half threshold")
        if k==2 and any(dot([dot(row,y) for row in P],x) for y,cy in zip(vs,ks) if c!=cy):
            raise ValueError("two-color tool requires exclusions already paired cross-orthogonally")
        vs.append(x);ks.append(c)
    return P,C,k,vs,ks


def rotate(P,C,k,vs,ks,t):
    n=len(P);targets=[];C=C[:]
    for c in ks:
        other=[i for i in range(k) if i!=c]
        if k==2:
            targets.append([(len(C),F(1))]);C.append(other[0])
        else:
            targets.append([(len(C),F(3,5)),(len(C)+1,F(4,5))]);C.extend(other[:2])
    N=len(C);D=([[a for a in r]+[F(0)]*(N-n) for r in P]+[[F(0)]*N for _ in range(N-n)])
    U=ident(N);cs=(1-t*t)/(1+t*t);sn=2*t/(1+t*t)
    for v,aslots in zip(vs,targets):
        b=[(i,x) for i,x in enumerate(v) if x]
        for i,x in b:
            for j,y in b:
                U[i][j]+=(cs-1)*x*y
        for i,x in aslots:
            for j,y in aslots:
                U[i][j]+=(cs-1)*x*y
            for j,y in b:
                U[i][j]+=sn*x*y;U[j][i]-=sn*x*y
    return mul(mul(U,D),transp(U)),C,D


def solve(spec):
    P,C,k,vs,ks=parse(spec)
    base=color_inertia(P,C,k)
    desired=[p+z-ks.count(i) for i,(p,n,z) in enumerate(base)]
    t=rat(spec.get("half_angle","1/10"))
    if not 0<t<=1: raise ValueError("initial half-angle parameter must lie in (0,1]")
    steps=0
    while True:
        Q,colors,D=rotate(P,C,k,vs,ks,t)
        after=color_inertia(Q,colors,k)
        if [p+z for p,n,z in after]==desired:
            break
        t/=2;steps+=1
        if steps>60: raise ValueError("trial limit; try a smaller half-angle parameter")
    diff=sum((Q[i][j]-D[i][j])**2 for i in range(len(Q)) for j in range(len(Q)))
    return {"desired_and_certified_ranks":desired,"initial_color_inertia":base,
            "final_color_inertia":after,"half_angle_parameter":str(t),
            "halvings":steps,"colors":colors,"rotated_projection":[list(map(str,r)) for r in Q],
            "projection_squared_frobenius_change":str(diff),"tv_error_squared_upper":str(diff/2)}


def example():
    return {"projection":[["1/2","1/2",0],["1/2","1/2",0],[0,0,0]],
            "colors":[0,1,2],"exclude":[[1,0,0],[0,1,0]]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example",action="store_true")
    args=p.parse_args()
    try:
        print(json.dumps(example() if args.example else solve(json.load(sys.stdin)),indent=2))
    except (ValueError,TypeError,KeyError,ZeroDivisionError) as e:
        print(str(e),file=sys.stderr)
        raise SystemExit(2)
