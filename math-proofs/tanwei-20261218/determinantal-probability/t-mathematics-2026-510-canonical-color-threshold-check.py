#!/usr/bin/env python3
"""Author replay for #510: exact inertia and half-mode buffer construction."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
import copy
import json
from pathlib import Path
import random
import subprocess
import sys
import canonical_color_threshold as tool


def det(A):
    A=[r[:] for r in A];n=len(A);s=F(1)
    for k in range(n):
        p=next((i for i in range(k,n) if A[i][k]),None)
        if p is None:return F(0)
        if p!=k:
            A[k],A[p]=A[p],A[k];s=-s
        v=A[k][k];s*=v
        for i in range(k+1,n):
            u=A[i][k]/v
            for j in range(k+1,n): A[i][j]-=u*A[k][j]
    return s


def enc(P):
    return [[str(x) for x in r] for r in P]


def rank1_pairs(colors,exclude):
    n=len(colors);P=[[F(0) for _ in colors] for _ in colors]
    for i in range(0,n,2):
        for j,k in product((i,i+1),repeat=2):P[j][k]=F(1,2)
    vs=[[int(i==j) for i in range(n)] for j in exclude]
    return {"projection":enc(P),"colors":colors,"exclude":vs}


def exact_count_law(P,C,base):
    r=int(sum(P[i][i] for i in range(len(P))))
    k=len(base);out={}
    for I in combinations(range(len(C)),r):
        i=tuple(sum(C[j]==h for j in I)-base[h] for h in range(k))
        p=det([[P[j][l] for l in I] for j in I])
        if p:out[i]=out.get(i,0)+p
    assert sum(out.values())==1
    return out


def orthogonally_mix_within_colors(spec):
    P=[[F(a) for a in row] for row in spec["projection"]]
    C=spec["colors"];n=len(C);U=tool.ident(n)
    for c in set(C):
        pts=[i for i,t in enumerate(C) if t==c]
        if len(pts)<2:continue
        i,j=pts[:2]
        U[i][i]=U[j][j]=F(3,5)
        U[i][j]=F(-4,5);U[j][i]=F(4,5)
    out=copy.deepcopy(spec)
    out["projection"]=enc(tool.mul(tool.mul(U,P),tool.transp(U)))
    out["exclude"]=[[str(sum(a*b for a,b in zip(row,x))) for row in U] for x in spec["exclude"]]
    return out


def regression_inertia():
    rng=random.Random(510);hits=0
    for n in range(2,9):
        for _ in range(9):
            P=[[F(rng.randrange(-2,3)) if j>i else F(i==j)
                for j in range(n)] for i in range(n)]
            diag=[rng.randrange(-1,2) for i in range(n)]
            D=[[F(x)*(i==j) for j in range(n)] for i,x in enumerate(diag)]
            M=tool.mul(tool.mul(P,D),tool.transp(P))
            assert tool.inertia(M)==(diag.count(1),diag.count(-1),diag.count(0))
            hits+=1
    assert tool.inertia([[F(0),F(3)],[F(3),F(0)]])==(1,1,0)
    return hits+1


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    h=json.loads(cli("--example")[1])
    out=json.loads(cli(None,h)[1])
    assert out["desired_and_certified_ranks"]==[0,0,0]
    assert len(out["colors"])==7
    assert F(out["tv_error_squared_upper"])<F(1,5)
    fixtures=[
       h,
       rank1_pairs([0,1,0,1],[0,3]),
       rank1_pairs([0,1,0,1],[0,2]),
       rank1_pairs([0,1,1,2,2,0],list(range(6))),
       rank1_pairs([0,1,2,3,0,2],[1,2,3,5]),
       rank1_pairs([0,1,0,1,0,1],[0,3,4])]
    fixtures+=[orthogonally_mix_within_colors(a) for a in fixtures[1:]]
    laws=0
    for spec in fixtures:
        z=tool.solve(spec)
        base=z["desired_and_certified_ranks"]
        A=[[F(x) for x in row] for row in spec["projection"]]
        B=[[F(x) for x in row] for row in z["rotated_projection"]]
        assert tool.mul(B,B)==B and tool.transp(B)==B
        assert sum(A[i][i] for i in range(len(A)))==sum(B[i][i] for i in range(len(B)))
        _,_,k,vs,ks=tool.parse(spec)
        inertia=tool.color_inertia(A,spec["colors"],k)
        assert base==[p+v-ks.count(i) for i,(p,n,v) in enumerate(inertia)]
        assert base==[p+v for p,n,v in tool.color_inertia(B,z["colors"],k)]
        if len(spec["colors"])<=4:
            p=exact_count_law(A,spec["colors"],base)
            q=exact_count_law(B,z["colors"],base)
            tv=sum(abs(p.get(w,0)-q.get(w,0)) for w in set(p)|set(q))/2
            assert tv**2<=F(z["tv_error_squared_upper"])
            laws+=1
    # One target that can only be approached by allowing small mixing.
    vals=[]
    for t in ("1/5","1/20","1/100","1/1000"):
        v=tool.solve(dict(h,half_angle=t))
        assert v["desired_and_certified_ranks"]==[0,0,0]
        vals.append(F(v["tv_error_squared_upper"]))
    assert all(a>b for a,b in zip(vals,vals[1:]))

    bad=[
      rank1_pairs([0,1],[0,1]),
      dict(h,exclude=[[0,0,1]]),
      dict(h,exclude=[[1,0,0],[1,0,0]]),
      dict(h,exclude=[["3/5","4/5",0]]),
      dict(h,half_angle="0")]
    for x in bad: assert cli(None,x)[0]==2
    n=regression_inertia()
    print(f"{n} exact inertia controls; {len(fixtures)} buffered projections, "
          f"{laws} exact color-law TV comparisons; 4 shrinking buffers, 5 rejections, CLI OK")
    print("three-color net-positive counterpart baseline:",out["desired_and_certified_ranks"],
          "; two-color half pair correctly rejected")


if __name__=="__main__":
    run()
