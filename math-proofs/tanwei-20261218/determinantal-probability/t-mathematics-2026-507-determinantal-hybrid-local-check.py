#!/usr/bin/env python3
"""Author replay for #507: exact weights, singular phases, and cactus counts."""
from fractions import Fraction as F
from math import comb,pi,sqrt
from itertools import combinations,product
import copy
import json
from pathlib import Path
import random
import subprocess
import sys
import color_multiscale_split as tool


def identity(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]


def diag(x):
    return [[a*(i==j) for j in range(len(x))] for i,a in enumerate(x)]


def mul(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]


def add(A,B,s=1):
    return [[a+s*b for a,b in zip(r,t)] for r,t in zip(A,B)]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def transpose(A):
    return [list(x) for x in zip(*A)]


def reflector(v):
    n=len(v);a=sum(i*i for i in v)
    return [[F(i==j)-F(2*x*y,a) for j,y in enumerate(v)] for i,x in enumerate(v)]


def cp(a,b):
    return a[0]+b[0],a[1]+b[1]


def cm(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def cneg(a):
    return -a[0],-a[1]


def cd(z,A):
    return [[cm(z,(v,0)) for v in r] for r in A]


def cadd(A,B):
    return [[cp(a,b) for a,b in zip(r,s)] for r,s in zip(A,B)]


def det2(M):
    return cp(cm(M[0][0],M[1][1]),cneg(cm(M[0][1],M[1][0])))


def pbin(m,k,p):
    return F(comb(m,k))*p**k*(1-p)**(m-k) if 0<=k<=m else F(0)


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    s0=json.loads(cli("--example")[1]);v=json.loads(cli(None,s0)[1])
    best=[r for r in v["candidates"] if r["threshold_recovery_certified"]]
    assert len(best)==1 and best[0]["partition"]==[["A","B"],["C","D"]]
    assert best[0]["cross_total"]=="1/4" and best[0]["det_internal_covariance"]=="60000"
    assert best[0]["fast_eigenvalue_lower"]=="200"

    rng=random.Random(507); splits=0
    for sizes in [(2,2),(2,1,3),(4,2,2),(1,3,1,3)]:
        labels=[str(i) for i in range(sum(sizes))]
        groups=[];j=0
        for n in sizes:
            groups.append(tuple(range(j,j+n)));j+=n
        for _ in range(6):
            W=[[F(0) for i in labels] for i in labels]
            for G in groups:
                for i,j in zip(G,G[1:]):
                    W[i][j]=W[j][i]=F(rng.randrange(1,10))*10000
            ix={i:j for j,G in enumerate(groups) for i in G}
            for i,j in combinations(range(len(W)),2):
                if ix[i]!=ix[j]:
                    W[i][j]=W[j][i]=F(rng.randrange(3),4)
            o=tool.certify(W,labels,groups)
            assert o["qualified"] and o["threshold_recovery_certified"]
            assert tool.components(W,F(o["cross_total"]))==groups
            spec={"weights":[list(map(str,row)) for row in W]}
            r=tool.solve(spec)
            assert o["partition"] in [z["partition"] for z in r["candidates"]]
            # Since every internal component is a tree, each true cofactor
            # equals product of its edge weights.
            a=prod_pairs([W[i][j] for G in groups for i,j in zip(G,G[1:])])
            assert F(o["det_internal_covariance"])==a
            splits+=1

    proj_checks=0
    for n in (4,5,6):
        for _ in range(12):
            v=[rng.randrange(1,8) for _ in range(n)];H=reflector(v)
            V=[row[:2] for row in H]
            P=mul(V,transpose(V));Q=add(identity(n),P,-1)
            G=[int(i>=n//2) for i in range(n)]
            Q0=[[P[i][j] if G[i]==G[j] else F(0)
                 for j in range(n)] for i in range(n)]
            R=add(P,Q0,-1)
            S=sum(P[i][j]**2 for i,j in combinations(range(n),2) if G[i]!=G[j])
            assert tr(add(Q0,mul(Q0,Q0),-1))==tr(mul(R,R))==2*S
            U=diag([F((-1)**g) for g in G])
            z=[F(rng.randrange(-4,5),40) for i in range(n)]
            s=max(map(abs,z))
            Fm=diag(z)
            value=tr(mul(Fm,mul(P,mul(U,mul(P,mul(U,Q))))))
            assert abs(value)<=12*s*S
            proj_checks+=1

    adj=0
    U=reflector([2,5]); V=reflector([3,8])
    for a,b in product((F(0),F(1,3),F(4,5),F(1)),repeat=2):
        T=mul(U,mul(diag([a,b]),V))
        E=[[F(rng.randrange(-9,10),7) for _ in range(2)] for _ in range(2)]
        exact=abs(T[1][1]*E[0][0]+T[0][0]*E[1][1]-T[1][0]*E[0][1]-T[0][1]*E[1][0])
        delta=2-a*a-b*b
        rhs=abs(tr(mul(transpose(T),E)))+3*tool.sqrt_upper(
                                           delta*tr(mul(transpose(E),E)))
        assert exact<=rhs*(1+delta/32)**(-16)
        adj+=1

    # Noncommuting PSD triple with a genuinely zero slow determinant at pi.
    A=[[[F(1,5),F(1,10)],[F(1,10),F(2,5)]],
       [[F(3,10),F(-1,10)],[F(-1,10),F(1,2)]],
       [[F(1,2),F(0)],[F(0),F(1,10)]]]
    assert mul(A[0],A[1])!=mul(A[1],A[0])
    S=tr(mul(add(A[0],A[1]),A[2]))
    assert S==F(17,50)
    Ms=cadd(cadd(cd((1,0),A[0]),cd((1,0),A[1])),cd((-1,0),A[2]))
    assert det2(Ms)==(0,0)
    z=(F(399,401),F(40,401))
    Msf=cadd(cadd(cd(z,A[0]),cd((1,0),A[1])),cd((-1,0),A[2]))
    p=det2(Msf)
    assert p!=(0,0)

    # Simple cactus with one bridge triangle: exact near-central difference.
    pr=F(2,3); ratios=[]
    for m in (48,192,768,3072):
        x=int(float(m*pr)+sqrt(m))
        d=pbin(m,x-1,pr)-pbin(m,x,pr)
        exact_difference=pr*(1-pr)*d
        coef=d/pbin(m,x,pr)
        assert coef==F(x)*(1-pr)/(pr*(m-x+1))-1
        ratios.append(m*float(exact_difference))
    assert 0.07 < ratios[-1]<0.11

    bad=[]
    for i in range(3):
        b=copy.deepcopy(s0)
        if i==0: b["weights"][0][0]=1
        if i==1: b["weights"][0][1]="-1"
        if i==2: b["partition"]=[["A","C"],["B","C"]]
        bad.append(b)
    b={"weights":[[0,2],[2,0]],"partition":[["0"],["1"]]}
    bad.append(b)
    for b in bad: assert cli(None,b)[0]==2
    off=tool.solve(dict(s0,partition=[["A","C"],["B","D"]]))
    assert not off["qualified"]
    print(f"{splits} exact hidden partition recoveries, {proj_checks} projected trace checks, "
          f"{adj} adjugate derivatives, a singular noncommuting phase, "
          "4 exact cactus rates, 4 rejected inputs, CLI OK")
    print("last cactus m times point dependence:",f"{ratios[-1]:.12f}")


def prod_pairs(xs):
    r=F(1)
    for v in xs: r*=v
    return r


if __name__=="__main__":
    run()
