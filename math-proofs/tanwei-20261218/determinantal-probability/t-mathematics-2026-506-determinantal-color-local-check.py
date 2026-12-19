#!/usr/bin/env python3
"""Exact author replay for #506."""
from fractions import Fraction as F
from itertools import product, permutations
from math import comb,pi,sqrt
import json
from pathlib import Path
import subprocess
import sys
import determinantal_color_local as tool


def det2(A):
    return A[0][0]*A[1][1]-A[0][1]*A[1][0]


def convolve(X,Y):
    out={}
    for i,x in X.items():
        for j,y in Y.items():
            k=tuple(a+b for a,b in zip(i,j))
            out[k]=out.get(k,F(0))+x*y
    return {a:b for a,b in out.items() if b}


def seed_law(A):
    # One rank-two matrix block. First two colors retained.
    out={}
    for i,Mi in enumerate(A):
        e=tuple(2*int(i==j) for j in range(2))
        out[e]=out.get(e,F(0))+det2(Mi)
        for j in range(i):
            Mj=A[j]
            e=tuple(int(i==s)+int(j==s) for s in range(2))
            M=[[Mi[u][v]+Mj[u][v] for v in range(2)] for u in range(2)]
            p=det2(M)-det2(Mi)-det2(Mj)
            out[e]=out.get(e,F(0))+p
    assert sum(out.values())==1
    return out


def blocks(A,b):
    n=len(A)
    N=n*b
    return [[str(A[i%n][j%n] if i//n==j//n else 0) for j in range(N)] for i in range(N)]


def gmul(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def gpow(a,k):
    out=(1,0)
    for _ in range(k): out=gmul(out,a)
    return out


def complex_cf_sq(dist,z):
    a,b=F(0),F(0)
    for y,p in dist.items():
        u,v=gmul(gpow(z[0],y[0]),gpow(z[1],y[1]))
        a+=p*u;b+=p*v
    return a*a+b*b


def cactus(m):
    n=1;edges=[]
    for a,b,c in [(0,1,m),(2,3,m),(0,2,3)]:
        for _ in range(c):
            edges.extend([[0,n,str(a),1],[n,n+1,str(b),1],[n+1,0,str(b),1]])
            n+=2
    return {"kind":"graph","vertices":n,"edges":edges}


def independent_laplace(W):
    k=len(W)
    return [[sum(W[i][j] for j in range(k) if j!=i) if i==h else -W[i][h]
             for h in range(k-1)] for i in range(k-1)]


def small_tree_det(W):
    # Exact matrix-tree polynomial by Prüfer codes.
    k=len(W)
    out=F(0)
    for code in product(range(k),repeat=k-2):
        deg=[1+code.count(i) for i in range(k)]
        p=F(1)
        for j in code:
            i=next(i for i,n in enumerate(deg) if n==1)
            p*=W[i][j];deg[i]=0;deg[j]-=1
        i,j=[i for i,n in enumerate(deg) if n==1]
        out+=p*W[i][j]
    return out


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    assert cli("--example")[0]==0
    o=json.loads(cli(None,json.loads(cli("--example")[1]))[1])
    assert o["qualified"] and o["point"]==[5,6]
    assert o["det_covariance"]=="256/27"

    A=[
        [[F(3,5),F(0)],[F(0),F(1,10)]],
        [[F(1,5),F(1,10)],[F(1,10),F(3,10)]],
        [[F(1,5),F(-1,10)],[F(-1,10),F(3,5)]]]
    assert tool.mul(A[0],A[1])!=tool.mul(A[1],A[0])
    seed=seed_law(A)
    obs=0; four=0
    for b in (8,10,12):
        law={(0,0):F(1)}
        for _ in range(b): law=convolve(law,seed)
        m=(b,b//2)
        spec={"kind":"tuple","matrices":[blocks(X,b) for X in A],"point":list(m)}
        o=tool.estimate(spec);mu=list(map(F,o["means"]))
        assert o["qualified"]
        mu=mu[:-1]
        assert mu==[sum(p*y[i] for y,p in law.items()) for i in range(2)]
        S=[[sum(p*(y[i]-mu[i])*(y[j]-mu[j]) for y,p in law.items()) for j in range(2)]
           for i in range(2)]
        assert [[F(x) for x in row] for row in o["covariance_reduced"]]==S
        K={tuple(int(i) for i in row["indices"]):F(row["coefficient"]) for row in o["third_cumulant"]}
        for t in product(range(-2,3),repeat=2):
            expect=sum(p*sum(t[i]*(y[i]-mu[i]) for i in range(2))**3 for y,p in law.items())
            assert sum(a*t[i]*t[j]*t[k] for (i,j,k),a in K.items())==expect
            obs+=1
        J,det=tool.inverse_det(S)
        h=[m[i]-mu[i] for i in range(2)]
        u=[sum(x*y for x,y in zip(row,h)) for row in J]
        term=F(0)
        for y,p in law.items():
            D=[y[i]-mu[i] for i in range(2)]
            dot=sum(D[i]*u[i] for i in range(2))
            q=sum(D[i]*J[i][j]*D[j] for i in range(2) for j in range(2))
            term+=p*(dot**3-3*q*dot)/6
        assert F(o["correction_multiplier"])==1+term
        phases=[(1,0),(0,1),(-1,0),(0,-1)]
        W=[[b*tool.pairtr(X,Y) for Y in A] for X in A]
        assert small_tree_det(W)==det
        assert independent_laplace(W)==S
        for z in product(phases,repeat=2):
            zz=list(z)+[(1,0)]
            energy=sum(W[i][j]*(1-sum(x*y for x,y in zip(zz[i],zz[j])))
                       for i in range(3) for j in range(i+1,3))
            assert complex_cf_sq(law,z)<=(1+2*energy/16)**(-16)
            four+=1

    for m in (3,6,9,12):
        spec=cactus(m)
        o=tool.estimate(spec)
        assert not o["qualified"]
        assert list(map(F,o["means"]))==[F(2*m,3)+2,F(4*m,3),F(2*m,3)+4,F(4*m,3)]
        assert F(o["det_covariance"])==F(2*m,9)**2*F(2,3)
    # Exact sequence of count vectors represented by unimodular X,Y,Z.
    lim=F(4,9)*sqrt(4*pi/3)
    for m in (60,240,960):
        x=F(comb(m,2*m//3)*2**(2*m//3),3**m)
        g=(2*pi*2*m/9)**(-1/2)
        ratio=(float(x)/g)**2*lim
        assert abs(ratio-lim)<1/m
    assert abs(lim-1)>0.08
    bad=[
       {"kind":"graph","vertices":3,"edges":[[0,1,"a",1],[0,1,"b",1]]},
       {"kind":"tuple","matrices":[[[1,0],[0,1]],[[1,0],[0,0]]]},
       {"kind":"tuple","matrices":[[[0,1],[1,0]],[[1,-1],[-1,1]]]},
       dict(tool.example(),lambda_lower="100"),
       dict(tool.example(),point=["5",6])]
    for spec in bad: assert cli(None,spec)[0]==2
    print(f"{obs} exact cumulant directions on noncommuting counts, {four} torus checks, "
          "3 exact Edgeworth multipliers and color-tree determinants, "
          "4 simple-cactus controls, 5 rejections and CLI OK")
    print("cactus center ratio limit:",f"{lim:.12f}")


if __name__=="__main__":
    run()
