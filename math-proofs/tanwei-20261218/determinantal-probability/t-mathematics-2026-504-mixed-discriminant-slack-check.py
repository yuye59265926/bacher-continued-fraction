#!/usr/bin/env python3
"""Author replay for #504, standard library and exact rational arithmetic."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial
import copy
import json
from pathlib import Path
import random
import subprocess
import sys
import mixed_discriminant_slack as tool


def serialize(M):
    return [[str(a) for a in row] for row in M]


def exp_lower(x,q=6):
    return sum(x**j/factorial(j) for j in range(q+1))


def eye(n,scale=1):
    return [[F(scale)*(i==j) for j in range(n)] for i in range(n)]


def perturb(n,t):
    A=[eye(n,F(1,n)) for _ in range(n)]
    A[0][0][0]+=t;A[0][1][1]-=t
    A[1][0][0]-=t;A[1][1][1]+=t
    return A


def plus(P,Q,c=1):
    return [[a+c*b for a,b in zip(u,v)] for u,v in zip(P,Q)]


def projectors(q):
    return [[[u*v for u in col] for v in col] for col in zip(*q)]


def reflection(v):
    a=sum(i*i for i in v)
    return [[F(i==j)-F(2*u*w,a) for j,w in enumerate(v)] for i,u in enumerate(v)]


def mixture(n,rng):
    Y=[tool.zero(n) for _ in range(n)]
    weights=list(range(1,5))
    for k in weights:
        v=[rng.randrange(-5,6) for _ in range(n)]
        if not any(v):
            v[0]=1
        p=projectors(reflection(v))
        rng.shuffle(p)
        Y=[plus(X,P,F(k,sum(weights))) for X,P in zip(Y,p)]
    return Y


def tree_distribution(spec):
    n=spec["vertices"];r=n-1;edges=spec["edges"]
    colors=sorted({c for _,_,c,_ in edges})
    v0=(0,)*len(colors);D={}
    for S in combinations(edges,r):
        comp=list(range(n));k=list(v0);p=F(1)
        for u,v,c,w in S:
            if comp[u]==comp[v]:
                p=F(0)
                break
            old,new=comp[v],comp[u]
            comp=[new if a==old else a for a in comp]
            k[colors.index(c)]+=1;p*=F(w)
        if p:
            a=tuple(k);D[a]=D.get(a,F(0))+p
    t=sum(D.values());return {k:p/t for k,p in D.items()}


def poisson_one(xs):
    a=F(1);b=F(0)
    for p in xs:
        a,b=a*(1-p),b*(1-p)+a*p
    return b


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    spec=json.loads(cli("--example")[1])
    result=json.loads(cli(None,spec)[1])
    assert result["actual"]=="11/25"
    assert result["max_squared_deviation"]=="1/20"
    assert result["classical_lower"]=="3/8"

    ne=0
    for weight in (1,2,3,7):
        # Identical per-edge color splits: exact multinomial equality.
        G={"kind":"graph","vertices":3,"compute_exact":True,
           "edges":[[i,j,c,weight*(i+j+1)] for i,j in combinations(range(3),2)
                    for c in ("A","B")]}
        out=tool.solve(G)
        assert out["actual"]=="1/2" and out["rational_improved_lower"]=="1/2"
        ne+=1
    graphs=[
      spec,
      {"kind":"graph","vertices":3,"compute_exact":True,
       "edges":[[0,1,"A",1],[0,1,"B",2],[1,2,"A",2],[1,2,"B",1]]},
      {"kind":"graph","vertices":4,"compute_exact":True,
       "edges":[[u,v,c,1] for u,v in combinations(range(4),2) for c in "ABC"]},
      {"kind":"graph","vertices":6,"compute_exact":True,
       "edges":[[u,v,c,1] for u,v in combinations(range(5),2)
                 for c in ["red" if min(v-u,5-v+u)==1 else "blue"]]+[[0,5,"green","5/3"]]}
    ]
    for G in graphs:
        o=tool.solve(G);dist=tree_distribution(G);mean=tuple(o["integer_means"])
        assert F(o["actual"])==dist[mean]
        for i,a in enumerate(mean):
            assert sum(k[i]*p for k,p in dist.items())==a
            assert sum((k[i]-a)**2*p for k,p in dist.items())==F(o["variances"][i])
        assert F(o["actual"])>=F(o["classical_lower"])*exp_lower(F(o["log_gain_lower"]))
    rng=random.Random(504)
    nc=0;noncommute=0
    for n in range(2,7):
        for A in [perturb(n,F(1,k*n)) for k in (2,3,5)]+[mixture(n,rng) for _ in range(5)]:
            o=tool.solve({"kind":"tuple","matrices":[serialize(M) for M in A],"compute_exact":True})
            assert F(o["actual"])>=F(o["classical_lower"])*exp_lower(F(o["log_gain_lower"]))
            if A[0][0][0]>F(1,n) and all(A[i]==eye(n,F(1,n)) for i in range(2,n)) \
                    and not any(A[0][i][j] for i in range(n) for j in range(n) if i!=j):
                assert F(o["actual"])/F(o["classical_lower"])==1+F(n,n-1)*F(o["max_squared_deviation"])
            if any(tool.mul(X,Y)!=tool.mul(Y,X) for X,Y in combinations(A,2)):
                noncommute+=1
            nc+=1
    assert noncommute>0

    bern=0; transfer=0
    for n in range(2,10):
        for _ in range(32):
            t=[rng.randrange(10) for _ in range(n)]
            if not any(t):
                t[0]=1
            xs=[F(a,sum(t)) for a in t]
            p=poisson_one(xs)
            v=sum((p-F(1,n))**2 for p in xs)
            assert p>=F(n-1,n)**(n-1)*exp_lower(v/2)
            bern+=1
            Q=mixture(n,rng)[0]
            s=[F(rng.randrange(1,20)) for _ in range(n)]
            avg=sum(s[i]**2*Q[i][i] for i in range(n))
            r=[x*x/avg for x in s]
            B=[[s[i]*s[j]/avg*Q[i][j] for j in range(n)] for i in range(n)]
            u=sum((Q[i][j]-F(i==j,n))**2 for i in range(n) for j in range(n))
            e=sum((B[i][j]-F(i==j,n))**2 for i in range(n) for j in range(n))
            KL=F(0)
            for i in range(n):
                b,c=B[i][i],Q[i][i]
                KL+=max(2*(b-c)**2,(b+c)/8 if r[i]>2 else 0)
            # Lower-bounds for binary KL suffice for the matrix transfer.
            assert e<=17*KL+6*u
            transfer+=1

    bad=[
      {"kind":"tuple","matrices":[[[1,2],[2,0]],[[0,-2],[-2,1]]]},
      {"kind":"tuple","matrices":[[[1,0],[0,0]],[[1,0],[0,0]]]},
      {"kind":"tuple","matrices":[[[1,0],[0,0]],[[0,1],[0,1]]]},
      {"kind":"graph","vertices":3,"edges":[[0,1,"x",1]]},
      {"kind":"graph","vertices":3,"edges":[[0,1,"x",1],[1,2,"y",1],[2,0,"y",1]]},
      {"kind":"graph","vertices":2,"edges":[[0,1,"x","-1"]]},
      {"kind":"graph","vertices":2,"edges":[[0,1,"x",1.0]]}]
    for x in bad:
        assert cli(None,x)[0]==2
    print(f"{ne} proportional equality cases, {len(graphs)} enumerated colored graphs, "
          f"{nc} exact matrix tuples ({noncommute} noncommuting), "
          f"{bern} Poisson-binomial and {transfer} transfer checks, 7 rejections, CLI OK")
    print("K5: actual",result["actual"],"rational lower",result["rational_improved_lower"],
          "log gain",result["log_gain_lower"])


if __name__=="__main__":
    run()
