#!/usr/bin/env python3
"""Author replay for #511: independent Cauchy--Binet and squarefree log."""
from fractions import Fraction as F
from itertools import combinations
import copy
import json
from pathlib import Path
import random
import subprocess
import sys
import determinantal_rank_flag as tool


def exact_det(A):
    A=[r[:] for r in A];v=F(1);n=len(A)
    for j in range(n):
        k=next((i for i in range(j,n) if A[i][j]),None)
        if k is None:return F(0)
        if k!=j:A[j],A[k]=A[k],A[j];v=-v
        p=A[j][j];v*=p
        for i in range(j+1,n):
            a=A[i][j]/p
            for h in range(j+1,n):A[i][h]-=a*A[j][h]
    return v


def vector_columns(n,layers,rng):
    s=len(layers);cols=[];start=0
    U=[[F(int(i==j) if i>=j else rng.randrange(-2,3)) for j in range(n)] for i in range(n)]
    for g,dim in enumerate(layers):
        end=start+dim
        for k in range(start,end):
            v=[F(1 if h==k else rng.randrange(-3,4) if h<k else 0) for h in range(n)]
            cols.append((g,[sum(a*b for a,b in zip(r,v)) for r in U]))
        if end:
            v=[F(rng.randrange(-2,3) if i<end else 0) for i in range(n)]
            cols.append((g,[sum(a*b for a,b in zip(r,v)) for r in U]))
        start=end
    return cols


def direct(n,cols,layers,weight):
    s=len(layers);answer={}
    ranks=[sum(layers[:i+1]) for i in range(s-1)]
    for I in combinations(cols,n):
        v=exact_det([x for _,x in I])
        if not v:continue
        D=tuple(rank-sum(c<=j for c,_ in I) for j,rank in enumerate(ranks))
        assert min(D,default=0)>=0
        z=v*v
        for i,_ in I:z*=weight[i]
        answer[D]=answer.get(D,F(0))+z
    return answer


def squarefree_log(Fm,d):
    R={e:v for e,v in Fm.items() if e and v}
    P=dict(R);L={}
    for r in range(1,d+1):
        for e,v in P.items():L[e]=L.get(e,0)+F((-1)**(r-1),r)*v
        T={}
        for e,u in P.items():
            for f,v in R.items():
                if not e&f:
                    h=e|f;T[h]=T.get(h,0)+u*v
        P=T
    return L


def cases():
    rng=random.Random(511)
    for s in range(2,6):
        for r in range(7):
            layers=[1]*s
            if r in (1,3,5):
                layers[r%s]=0
            if r in (2,4,6):
                layers[(r-1)%s]=2
            if sum(layers)>6: layers[-1]=0
            yield layers,vector_columns(sum(layers),layers,rng),[F(i+2,i+1) for i in range(s)]


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    mini=json.loads(cli("--example")[1]);got=json.loads(cli(None,mini)[1])
    assert [q["actual_value"] for q in got["requested_coefficients"]]==["2","0","0","1"]
    assert got["log_intervals"]==[{"interval":[1,1],"value":"0"},
                                 {"interval":[1,2],"value":"1/2"},
                                 {"interval":[2,2],"value":"0"}]
    ncase=0;nm=0;nl=0;ns=0;irreducible=0
    for layers,cols,weights in cases():
        n=sum(layers);s=len(layers);d=s-1
        Ms=[]
        for j in range(s):
            Vs=[v for i,v in cols if i==j]
            Ms.append([[str(sum(a[i]*a[k] for a in Vs)) for k in range(n)] for i in range(n)])
        requested=[[i+1 for i in range(d) if mask>>i&1] for mask in range(1<<d)]
        z={"kind":"tuple","matrices":Ms,"groups":[[str(i)] for i in range(s)],
           "weights":{str(i):str(v) for i,v in enumerate(weights)},"sets":requested}
        R=tool.solve(z)
        P=direct(n,cols,layers,weights)
        base=P[(0,)*d]
        assert R["layer_dimensions"]==layers and F(R["face_weight"])==base
        Fm={}
        for mask,J in enumerate(requested):
            v=P.get(tuple(int(i+1 in J) for i in range(d)),F(0))
            assert F(R["requested_coefficients"][mask]["actual_value"])==v
            Fm[mask]=v/base
            nm+=1
        LL=squarefree_log(Fm,d)
        tab={tuple(a["interval"]):F(a["value"]) for a in R["log_intervals"]}
        for mask,J in enumerate(requested):
            if not J:continue
            want=tab[(J[0],J[-1])] if J[-1]-J[0]+1==len(J) else F(0)
            assert LL.get(mask,0)==want>=0
            nl+=1
        for j,vals in enumerate(R["single_seam_normalized_polynomials"]):
            for a,v in enumerate(vals):
                assert F(v)==P.get(tuple(a if i==j else 0 for i in range(d)),0)/base
                ns+=1
            assert not any(e[j]>=len(vals) and all(x==0 for h,x in enumerate(e) if h!=j) for e in P)
        if all(layers):
            noflag=dict(z,target={str(i):a for i,a in enumerate(layers)})
            del noflag["groups"]
            A=tool.solve(noflag)
            assert F(A["face_weight"])==base
        ncase+=1
    for m in range(1,7):
        nv=m+3
        edges=[[0,1,"high",1],[0,2,"low",1],[1,2,"low",1]]
        middles=[f"b{i:02d}" for i in range(m)]
        edges.extend([j+2,j+3,c,1] for j,c in enumerate(middles))
        groups=[["high"]]+[[c] for c in middles]+[["low"]]
        k=len(groups)-1
        z={"kind":"graph","vertices":nv,"edges":edges,"groups":groups,
           "sets":[list(range(1,k+1))]+[[j] for j in range(1,k+1)]}
        o=tool.solve(z)
        assert F(o["face_weight"])==2
        assert [a["normalized_value"] for a in o["requested_coefficients"]]==["1/2"]+["0"]*k
        assert len([a for a in o["log_intervals"] if F(a["value"])])==1
        irreducible+=1

    bad=[]
    b=copy.deepcopy(mini);del b["groups"];b["target"]={"high":3,"low":0,"middle":0};bad.append(b)
    b=copy.deepcopy(mini);b["weights"]={"high":0};bad.append(b)
    b=copy.deepcopy(mini);b["sets"]=[[1,1]];bad.append(b)
    b=copy.deepcopy(mini);b["groups"]=[["high"],["middle"]];bad.append(b)
    for b in bad:assert cli(None,b)[0]==2
    print(f"{ncase} exact flag fixtures; {nm} squarefree coefficients, "
          f"{nl} formal log coefficients, {ns} exact one-seam coefficients; "
          f"{irreducible} simple long-interval controls, 4 rejections and CLI OK")


if __name__=="__main__":
    run()
