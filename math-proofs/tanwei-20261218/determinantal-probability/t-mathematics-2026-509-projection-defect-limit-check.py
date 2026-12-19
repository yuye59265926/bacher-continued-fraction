#!/usr/bin/env python3
"""Author replay for #509; finite identities and explicit diffuse sequences."""
from fractions import Fraction as F
from itertools import combinations,product
from math import factorial
import copy
import json
from pathlib import Path
import random
import subprocess
import sys
import projection_defect_ledger as tool


def pair(t):
    z=1+t*t
    return [[1/z,t/z],[t/z,t*t/z]]


def diagonal_sum(A,B):
    m=len(A);n=len(B)
    return [r+[F(0)]*n for r in A]+[[F(0)]*m+r for r in B]


def reflector(u):
    s=sum(x*x for x in u)
    return [[F(i==j)-F(2*a*b,s) for j,b in enumerate(u)] for i,a in enumerate(u)]


def transpose(A):
    return [list(x) for x in zip(*A)]


def encoded(A):
    return [list(map(str,r)) for r in A]


def finite_centered_pgf(P,colors,R,z):
    n=len(P);r=int(sum(P[i][i] for i in range(n)))
    p=F(0)
    for I in combinations(range(n),r):
        p+=tool.det([[P[i][j] for j in I] for i in I])*prodF(z[colors[i]] for i in I)
    return p/prodF(z[c]**b for c,b in zip(colors,R))


def prodF(xs):
    a=F(1)
    for x in xs: a*=x
    return a


def texp(x,n=20):
    # positive reference, certified via next factorial and a ratio bound
    assert 0<=x<=1
    a=sum(x**j/factorial(j) for j in range(n+1))
    return a,a+x**(n+1)/factorial(n+1)/(1-x/(n+2))


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    spec=json.loads(cli("--example")[1]);out=json.loads(cli(None,spec)[1])
    assert F(out["centered_generating_value"])==F(11,10)
    assert out["candidate_escape"]["directed_escape_rates"]==[["0","1"],["0","0"]]
    assert F(out["candidate_escape"]["poisson_exponent"])==F(1,2)
    rng=random.Random(509);ncase=0;npgf=0
    for n in range(3,8):
        for _ in range(7):
            rank=rng.randrange(1,n)
            k=rng.randrange(2,min(n,4)+1)
            colors=[i%k for i in range(n)];rng.shuffle(colors)
            R=[rng.randrange(2) for i in range(n)]
            U=reflector([rng.randrange(1,12) for i in range(n)])
            V=[row[:rank] for row in U]
            P=tool.multiply(V,transpose(V))
            M=[[P[i][j]-(R[i] if i==j else 0) for j in range(n)] for i in range(n)]
            M2=tool.multiply(M,M)
            for i,j in product(range(n),repeat=2):
                assert (R[i]+R[j]-1)*M[i][j]+M2[i][j]==0
            for z in ([F(i+2,i+1) for i in range(k)], [F(-1 if i%2 else 2) for i in range(k)]):
                r=tool.solve({"projection":P,"colors":colors,"reference":R,"z":z})
                D=[(1-1/z[c]) if b else (z[c]-1) for c,b in zip(colors,R)]
                G=[[D[i]*a for a in row] for i,row in enumerate(M)]
                G2=tool.multiply(G,G)
                assert F(r["centered_generating_value"])==finite_centered_pgf(P,colors,R,z)
                assert F(r["linear_trace"])==sum(G[i][i] for i in range(n))
                assert F(r["quadratic_trace"])==sum(G2[i][i] for i in range(n))
                assert F(r["hilbert_schmidt_squared"])==sum(M2[i][i] for i in range(n))
                npgf+=1
            ncase+=1

    core=pair(F(1,2))
    spec={"projection":encoded(core),"colors":[0,1],"reference":[1,0],"z":[2,3]}
    beta=tool.solve(spec)
    E0=[[F(x) for x in r] for r in beta["block_energy"]]
    # Two modes: a persistent Bernoulli(1/5) and m^2 diffuse Bernoulli(1/(1+m^2)).
    for m in (4,8,12,24):
        n=m*m;p=F(1,n+1)
        same=n*p*p;cross=n*p*(1-p)
        assert 1-cross<3/n and same<1/n
        approach=F(11,10)*(1+p/2)**n
        lo,hi=texp(F(1,2))
        assert 0<F(11,10)*lo-approach<F(3,n)
    Q=[r[:] for r in E0]
    Q[0][3]+=1;Q[3][0]+=1
    o=tool.solve(dict(spec,limit_energy=encoded(Q)))
    assert F(o["candidate_escape"]["poisson_exponent"])==F(1,2)
    assert F(o["candidate_escape"]["linear_escape_trace"])==F(3,2)
    assert F(o["candidate_escape"]["quadratic_escape_trace"])==2

    roots=0
    for m in range(1,6):
        P=[];R=[];C=[]
        for j in range(1,m+1):
            P=diagonal_sum(P,pair(F(1,j+2)));R.extend((1,0));C.extend((0,1))
        for j in range(1,m+1):
            y=-(j+2)**2
            q=tool.solve({"projection":encoded(P),"reference":R,"colors":C,"z":[1,y]})
            assert q["centered_generating_value"]=="0"
            roots+=1

    bad=[]
    b=copy.deepcopy(spec);b["projection"][0][0]="1";bad.append(b)
    b=copy.deepcopy(spec);b["reference"]=[2,0];bad.append(b)
    b=copy.deepcopy(spec);b["z"]=[2,0];bad.append(b)
    badQ=[r[:] for r in Q];badQ[0][0]+=1
    bad.append(dict(spec,limit_energy=encoded(badQ)))
    badQ=[r[:] for r in Q];badQ[0][3]=badQ[3][0]=0
    bad.append(dict(spec,limit_energy=encoded(badQ)))
    for a in bad: assert cli(None,a)[0]==2

    print(f"{ncase} finite projections; {npgf} exact PGF and trace checks; "
          "4 diffuse finite approximations, 15 preserved roots, "
          "exact escape trace cancellation, 5 rejections and CLI OK")


if __name__=="__main__":
    run()
