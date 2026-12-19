#!/usr/bin/env python3
"""Exact finite projection/defect ledger for the subsequential limit theorem.

  python3 projection_defect_ledger.py --example
  python3 projection_defect_ledger.py < spec.json

Finite input data: symmetric rational projection, integer colors 0..k-1,
and a 0/1 reference diagonal. Optional z is a list of nonzero rational
coordinates for the centered generating function. Optional limit_energy
is a candidate block-energy matrix in order [color0 occupied, color0
empty, color1 occupied, ...]. A valid surplus gives an exact directed
rate ledger and trace cancellation, NOT proof of a sequence limit.
"""
import argparse
from fractions import Fraction as F
import json
import sys
if hasattr(sys,"set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def rat(x):
    if type(x) not in (int,str,F):
        raise ValueError("exact rationals only")
    return F(x)


def multiply(P,Q):
    cols=list(zip(*Q))
    return [[sum(x*y for x,y in zip(r,c) if x and y) for c in cols] for r in P]


def det(A):
    A=[r[:] for r in A];n=len(A);v=F(1)
    for i in range(n):
        j=next((j for j in range(i,n) if A[j][i]),None)
        if j is None: return F(0)
        if j!=i:
            A[i],A[j]=A[j],A[i];v=-v
        p=A[i][i];v*=p
        for j in range(i+1,n):
            a=A[j][i]/p
            A[j][i]=F(0)
            for k in range(i+1,n):
                A[j][k]-=a*A[i][k]
    return v


def parse(spec):
    P=[[rat(x) for x in row] for row in spec["projection"]];n=len(P)
    if not 1<=n<=100 or any(len(row)!=n for row in P):
        raise ValueError("projection size 1..100 required")
    if any(P[i][j]!=P[j][i] for i in range(n) for j in range(i)) or multiply(P,P)!=P:
        raise ValueError("must supply an exact symmetric projection")
    colors=spec["colors"];occ=spec["reference"]
    if len(colors)!=n or any(type(c) is not int or not 0<=c<24 for c in colors):
        raise ValueError("invalid colors")
    k=max(colors)+1
    if set(colors)!=set(range(k)):
        raise ValueError("colors must be contiguous")
    if len(occ)!=n or any(type(c) is not int or c not in (0,1) for c in occ):
        raise ValueError("reference must be a diagonal 0/1 state")
    return P,colors,occ,k


def energies(M,B,k):
    E=[[F(0) for i in range(2*k)] for _ in range(2*k)]
    for i,row in enumerate(M):
        for j,a in enumerate(row):
            E[B[i]][B[j]]+=a*a
    return E


def traces(E,d):
    t1=sum((-1 if i%2==0 else 1)*a*sum(row)
           for i,(a,row) in enumerate(zip(d,E)))
    t2=sum(d[i]*d[j]*a for i,row in enumerate(E) for j,a in enumerate(row))
    return t1,t2


def escape(limit,core,k,d=None):
    L=[[rat(v) for v in row] for row in limit]
    n=2*k
    if len(L)!=n or any(len(row)!=n for row in L):
        raise ValueError("candidate limit energy size must match the core")
    if any(L[i][j]!=L[j][i] or L[i][j]<core[i][j] for i in range(n) for j in range(n)):
        raise ValueError("candidate energy must be symmetric with nonnegative surplus")
    Q=[[L[i][j]-core[i][j] for j in range(n)] for i in range(n)]
    if any((i-j)%2==0 and Q[i][j] for i in range(n) for j in range(n)):
        raise ValueError("same-occupancy surplus cannot be lost in operator norm")
    A=[[Q[2*i][2*j+1] for j in range(k)] for i in range(k)]
    res={"directed_escape_rates":[[str(x if i!=j else 0) for j,x in enumerate(row)]
                                    for i,row in enumerate(A)],
         "invisible_same_color_escape":[str(A[i][i]) for i in range(k)]}
    if d is not None:
        t1,t2=traces(Q,d)
        res.update(linear_escape_trace=str(t1),quadratic_escape_trace=str(t2),
                   poisson_exponent=str(t1-t2/2))
    return res


def solve(spec):
    P,C,R,k=parse(spec);n=len(P)
    M=[[P[i][j]-(R[i] if i==j else 0) for j in range(n)] for i in range(n)]
    B=[2*c+(1-r) for c,r in zip(C,R)]
    E=energies(M,B,k)
    baseline=[sum(r for i,r in enumerate(R) if C[i]==c) for c in range(k)]
    charge=sum(P[i][i] for i in range(n))-sum(R)
    out={"baseline":baseline,"net_charge":str(charge),
         "hilbert_schmidt_squared":str(sum(sum(row) for row in E)),
         "block_order":[[i,occ] for i in range(k) for occ in ("occupied","empty")],
         "block_energy":[list(map(str,row)) for row in E]}
    d=None
    if "z" in spec:
        z=[rat(x) for x in spec["z"]]
        if len(z)!=k or any(not x for x in z):
            raise ValueError("need one nonzero rational parameter per color")
        d=[a for x in z for a in (1-1/x,x-1)]
        t1,t2=traces(E,d)
        Fz=det([[F(i==j)+d[B[i]]*M[i][j] for j in range(n)] for i in range(n)])
        out.update(centered_generating_value=str(Fz),linear_trace=str(t1),quadratic_trace=str(t2))
    if "limit_energy" in spec:
        out["candidate_escape"]=escape(spec["limit_energy"],E,k,d)
    return out


def example():
    return {"projection":[["4/5","2/5"],["2/5","1/5"]],
            "colors":[0,1],"reference":[1,0],"z":[2,3],
            "limit_energy":[["1/25",0,0,"29/25"],[0,0,0,0],
                            [0,0,0,0],["29/25",0,0,"1/25"]]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example",action="store_true")
    a=p.parse_args()
    try:
        print(json.dumps(example() if a.example else solve(json.load(sys.stdin)),indent=2))
    except (ValueError,TypeError,ZeroDivisionError,KeyError) as e:
        print(str(e),file=sys.stderr)
        raise SystemExit(2)
