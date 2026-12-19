#!/usr/bin/env python3
"""Author replay: rational graph projections and directed leakage (#508)."""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import factorial,prod,exp
import copy
import json
from pathlib import Path
import random
import subprocess
import sys
import determinantal_poisson_transfers as tool


def transpose(A):
    return [list(r) for r in zip(*A)]


def det(A):
    r=len(A);v=F(0)
    for p in permutations(range(r)):
        s=(-1)**sum(p[i]>p[j] for i in range(r) for j in range(i+1,r))
        v+=s*prod(A[i][p[i]] for i in range(r))
    return v


def inv(A):
    n=len(A);D=det(A)
    return [[F((-1)**(i+j))*det([[A[r][s] for s in range(n) if s!=i]
                  for r in range(n) if r!=j])/D for j in range(n)] for i in range(n)]


def graph_projection(T):
    r=len(T[0]);B=tool.eye(r)+T
    J=inv(tool.mul(transpose(B),B))
    return tool.mul(tool.mul(B,J),transpose(B)),J


def mass(P,C,r):
    k=max(C)+1;n=len(P);v={}
    for I in combinations(range(n),r):
        X=tuple(sum(C[i]==j for i in I) for j in range(k))
        p=det([[P[i][j] for j in I] for i in I])
        if p: v[X]=v.get(X,F(0))+p
    assert sum(v.values())==1
    return v


def pgf(mass,z):
    return sum(p*prod(a**k for a,k in zip(z,e)) for e,p in mass.items())


def exp_negative_interval(x,n=20):
    assert 0<=x<=1
    a=sum((-x)**j/factorial(j) for j in range(n+1))
    b=a+(-x)**(n+1)/factorial(n+1)
    return min(a,b),max(a,b)


def star_tv_upper(law,rates,base):
    sources=[i for i,rs in enumerate(rates) if any(rs)]
    assert all(i==2 for j in sources for i,x in enumerate(rates[j]) if x)
    assert sources==[0,1]
    alpha=[rates[i][2] for i in sources]; total=sum(alpha)
    lo,hi=exp_negative_interval(total)
    keys=set(law)
    for r,s in product(range(4),repeat=2):
        keys.add((base[0]-r,base[1]-s,base[2]+r+s))
    out=F(0)
    for e in keys:
        p=law.get(e,F(0)); j=(base[0]-e[0],base[1]-e[1])
        if min(j)<0 or e[2]!=base[2]+sum(j):
            out+=p
        else:
            denom=prod(a**r/factorial(r) for a,r in zip(alpha,j))
            out+=max(abs(p-lo*denom),abs(p-hi*denom))
    # Union bound on Poisson count >=4 in at least one coordinate.
    out+=sum(a**4/factorial(4)/(1-a/5) for a in alpha)
    return out/2


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    ex=json.loads(cli("--example")[1]); d=json.loads(cli(None,ex)[1])
    assert d["baseline"]==[1,1,0]
    assert F(d["directed_rates"][0][2])>F(d["directed_rates"][1][2])>0
    assert 0<F(d["total_variation_upper"])<F(1,5000)

    rng=random.Random(508)
    count=0;mom=0
    for r,e in [(2,1),(2,2),(2,3)]:
        for _ in range(8):
            T=[[F(rng.randrange(1,8),10**5) for i in range(r)] for j in range(e)]
            P,H=graph_projection(T)
            C=[0,1]+[2]*e
            eps=tool.frobsq(T)
            z={"kind":"projection","projection":[list(map(str,row)) for row in P],
               "colors":C,"rounded_projectors":["identity","identity","zero"],
               "epsilon_bound":str(eps)}
            o=tool.solve(z)
            assert o["baseline"]==[1,1,0]
            W=[[F(a) for a in row] for row in o["undirected_covariance_weights"]]
            rates=[[F(a) for a in row] for row in o["directed_rates"]]
            out=mass(P,C,r)
            testing=[(F(2),F(3,2),F(5,4)),(F(1,2),F(3),F(2))]
            for zt in testing:
                U=[[sum(t[i]*t[j] for t in T)*zt[2]+(zt[i] if i==j else 0)
                    for j in range(r)] for i in range(r)]
                assert pgf(out,zt)==det(U)*det(H)
                mom+=1
            for i,j in combinations(range(3),2):
                mi=sum(e[i]*p for e,p in out.items())
                mj=sum(e[j]*p for e,p in out.items())
                assert sum((e[i]-mi)*(e[j]-mj)*p for e,p in out.items())==-W[i][j]
            assert star_tv_upper(out,rates,o["baseline"])<=F(o["total_variation_upper"])
            count+=1

    # Noncommutation is visible in an invertible, square-root-free coordinate
    # representation of the same color matrices.
    for T in [[[F(1,1000),F(1,2000)]],[[F(1,10000),F(3,10000)],[F(1,10000),F(1,10000)]]]:
        _,M=graph_projection(T)
        A=tool.mul(M,[[F(1),F(0)],[F(0),F(0)]])
        B=tool.mul(M,[[F(0),F(0)],[F(0),F(1)]])
        assert tool.mul(A,B)!=tool.mul(B,A)

    cycles=[]
    for direction in (1,-1):
        n=12;k=3
        p=F(1,1000)
        A=[[[F(0) for _ in range(n)] for _ in range(n)] for _ in range(k)]
        R=[[[F(0) for _ in range(n)] for _ in range(n)] for _ in range(k)]
        for j in range(n):
            i=j%3;A[i][j][j]=1-p;A[(i+direction)%3][j][j]=p;R[i][j][j]=F(1)
        spec={"kind":"tuple","matrices":[[list(map(str,row)) for row in a] for a in A],
              "rounded_projectors":[[list(map(str,row)) for row in r] for r in R],
              "epsilon_bound":str(p)}
        o=tool.solve(spec)
        assert o["baseline"]==[4,4,4]
        assert F(o["squared_spectral_defect"])==2*n*p*p*(1-p)**2
        rates=[[F(x) for x in row] for row in o["directed_rates"]]
        for i in range(3):
            assert rates[i][(i+direction)%3]==4*p*(1-p)
            assert rates[i][(i-direction)%3]==0
        cycles.append(o)
    assert cycles[0]["undirected_covariance_weights"]==cycles[1]["undirected_covariance_weights"]
    assert cycles[0]["directed_rates"]!=cycles[1]["directed_rates"]

    sharp=[]
    for m in (30,120,480):
        p=F(1,2*m);r=m*p*(1-p);zeros=(1-p)**m
        lo,hi=exp_negative_interval(r)
        J=2*m*p*p*(1-p)**2
        assert lo-zeros>J/3
        sharp.append(float((lo-zeros)/J))

    bad=[]
    for key,val in [("epsilon_bound","1/10"),("epsilon_bound","0"),
                    ("rounded_projectors",["zero","identity","zero"]),
                    ("colors",[0,1,4])]:
        z=copy.deepcopy(ex);z[key]=val;bad.append(z)
    z=copy.deepcopy(ex);z["projection"][0][0]="1";bad.append(z)
    for z in bad: assert cli(None,z)[0]==2
    print(f"{count} exact graph projections and finite Poisson comparisons; "
          f"{mom} determinant generating-function checks; "
          "2 noncommuting checks, 2 opposite color flows, 3 sharp zero-probability checks,"
          " 5 rejections and CLI OK")
    print("last sharp lower separation / J ≈",f"{sharp[-1]:.10f}")


if __name__=="__main__":
    run()
