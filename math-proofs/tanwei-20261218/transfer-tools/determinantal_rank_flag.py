#!/usr/bin/env python3
"""Exact determinant rank flags, interval coefficients, and seam laws.

python3 determinantal_rank_flag.py --example
python3 determinantal_rank_flag.py < spec.json

kind 'tuple': symmetric rational PSD matrices, optional color labels.
kind 'graph': vertices and edges [u,v,color,positive rational weight].
Specify ordered groups of labels or target as a dictionary of integer quotas.
Optional weights gives color multipliers; sets requests 1-based unit deficits
(all other deficits zero). All arithmetic is rational.
"""
import argparse
from fractions import Fraction as F
from math import prod
import json
import sys
if hasattr(sys,"set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def q(x):
    if type(x) not in (int,str,F): raise ValueError("exact rationals only")
    return F(x)


def zeros(n,m):
    return [[F(0) for _ in range(m)] for _ in range(n)]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def t(A):
    return [list(x) for x in zip(*A)]


def mul(A,B):
    cols=t(B)
    return [[sum(x*y for x,y in zip(row,col) if x and y) for col in cols] for row in A]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b) if x and y)


def psd(A):
    A=[r[:] for r in A]
    while A:
        if any(A[i][i]<0 for i in range(len(A))):return False
        k=next((i for i in range(len(A)) if A[i][i]>0),None)
        if k is None:return not any(x for r in A for x in r)
        I=[i for i in range(len(A)) if i!=k]
        A=[[A[i][j]-A[i][k]*A[k][j]/A[k][k] for j in I] for i in I]
    return True


def elimination(A,need_inv=False):
    A=[r[:] for r in A];n=len(A)
    if need_inv:
        A=[r+[F(i==j) for j in range(n)] for i,r in enumerate(A)]
    row=0;det=F(1)
    for j in range(n):
        k=next((i for i in range(row,n) if A[i][j]),None)
        if k is None:continue
        if k!=row:A[k],A[row]=A[row],A[k];det=-det
        a=A[row][j];det*=a
        A[row]=[x/a for x in A[row]]
        for i in range(n):
            if i!=row and A[i][j]:
                v=A[i][j];A[i]=[x-v*y for x,y in zip(A[i],A[row])]
        row+=1
    return row,det if row==n else F(0),[r[n:] for r in A] if need_inv and row==n else None


def combine(Ms,n):
    A=zeros(n,n)
    for M in Ms:
        for i in range(n):
            for j in range(n):A[i][j]+=M[i][j]
    return A


def input_data(spec):
    kind=spec["kind"]
    if kind=="tuple":
        A=[[[q(a) for a in row] for row in M] for M in spec["matrices"]]
        if not A:raise ValueError("no matrices")
        labels=spec.get("colors",[str(i) for i in range(len(A))]);n=len(A[0])
        if len(labels)!=len(A) or len(set(labels))!=len(labels) or any(type(x) is not str for x in labels):
            raise ValueError("bad color labels")
        if any(len(M)!=n or any(len(row)!=n for row in M) or
                any(M[i][j]!=M[j][i] for i in range(n) for j in range(i)) or not psd(M) for M in A):
            raise ValueError("need equally sized symmetric PSD slices")
    elif kind=="graph":
        nv=spec["vertices"];n=nv-1;D={}
        if type(nv) is not int or not 2<=nv<=33:raise ValueError("graph size outside tool range")
        for u,v,c,w in spec["edges"]:
            w=q(w)
            if (type(u) is not int or type(v) is not int or u==v or not 0<=u<nv or
                not 0<=v<nv or type(c) is not str or w<=0):
                raise ValueError("bad colored edge")
            if c not in D:D[c]=zeros(n,n)
            M=D[c]
            if u<n:M[u][u]+=w
            if v<n:M[v][v]+=w
            if max(u,v)<n:M[u][v]-=w;M[v][u]-=w
        labels=sorted(D);A=[D[c] for c in labels]
    else:raise ValueError("unknown spec kind")
    if not 1<=len(A)<=14 or not 1<=n<=32:raise ValueError("input size outside tool range")
    weight=spec.get("weights",{})
    for i,name in enumerate(labels):
        z=q(weight.get(name,1))
        if z<=0:raise ValueError("positive color multipliers required")
        A[i]=[[a*z for a in row] for row in A[i]]
    if elimination(combine(A,n))[0]!=n:raise ValueError("sum must be positive definite")
    return n,labels,A


def flag(spec,n,labels,A):
    m=len(A)
    if "groups" in spec:
        lookup={x:i for i,x in enumerate(labels)}
        P=[[lookup[t] for t in b] for b in spec["groups"]]
        if not all(P) or sorted(i for b in P for i in b)!=list(range(m)):
            raise ValueError("groups must partition colors")
        return P
    x=[spec["target"][c] for c in labels]
    if m>12:raise ValueError("target tight-chain enumeration capped at 12 colors")
    if any(type(a) is not int or a<0 for a in x) or not sum(x)==n:
        raise ValueError("bad integer target counts")
    tight=[0];full=(1<<m)-1
    for mask in range(1,full+1):
        I=[i for i in range(m) if mask>>i&1]
        sz=sum(x[i] for i in I);rank=elimination(combine((A[i] for i in I),n))[0]
        if sz>rank:raise ValueError("target violates rank bound on "+str([labels[i] for i in I]))
        if sz==rank:tight.append(mask)
    P=[];old=0
    while old!=full:
        new=min((u for u in tight if u!=old and u&old==old),key=lambda u:(u.bit_count(),u))
        P.append([i for i in range(m) if (new^old)>>i&1]);old=new
    return P


def eigen_coeffs(M):
    n=len(M)
    if n==0:return [F(1)]
    R=M;p=[F(0)]
    for k in range(1,n+1):
        p.append(tr(R))
        if k<n:R=mul(R,M)
    H=[F(1)]
    for i in range(1,n+1):
        H.append(sum((-1)**(j-1)*p[j]*H[i-j] for j in range(1,i+1))/i)
    return H


def solve(spec):
    n,labels,A=input_data(spec)
    groups=flag(spec,n,labels,A)
    Bs=[combine((A[i] for i in b),n) for b in groups]
    orth=[];norm=[];layers=[]
    for M in Bs:
        start=len(orth)
        for col in t(M):
            v=col[:]
            for u,norm2 in zip(orth,norm):
                a=dot(u,v)/norm2
                if a:v=[x-a*y for x,y in zip(v,u)]
            a=dot(v,v)
            if a:orth.append(v);norm.append(a)
        layers.append(list(range(start,len(orth))))
    if len(orth)!=n:raise ValueError("flag basis not complete")
    coord=t(orth)
    B=[mul(mul(orth,M),coord) for M in Bs]
    Cs=[[[B[j][u][v] for v in I] for u in I] for j,I in enumerate(layers)]
    invs=[];f0=1/prod(norm)
    for C in Cs:
        _,det,inv=elimination(C,True)
        if not det:raise ValueError("zero compressed block determinant")
        f0*=det;invs.append(inv)
    gamma={}
    for a in range(len(layers)-1):
        L=layers[a]
        if not L:
            for j in range(a+1,len(layers)):gamma[(a+1,j)]=F(0)
            continue
        T=zeros(n,len(L))
        for i,l in enumerate(L): T[l][i]=F(1)
        for j in range(a+1,len(layers)):
            rows=layers[j]
            if rows:
                X=mul(invs[j],mul([B[j][i] for i in rows],T))
                for i,v in zip(rows,X):T[i]=[-x for x in v]
            gamma[(a+1,j)]=tr(mul(invs[a],mul(mul(t(T),B[j]),T)))
    result={"groups":[[labels[i] for i in b] for b in groups],
            "layer_dimensions":[len(I) for I in layers],
            "face_weight":str(f0),
            "log_intervals":[{"interval":[a,b],"value":str(v)}
                              for (a,b),v in sorted(gamma.items())]}
    polys=[]
    for j in range(len(layers)-1):
        I=layers[j];J=layers[j+1]
        D=[[B[j+1][i][h] for h in I] for i in I]
        if I and J:
            X=[[B[j+1][i][h] for h in J] for i in I]
            adj=mul(mul(X,invs[j+1]),t(X))
            D=[[a-b for a,b in zip(r,u)] for r,u in zip(D,adj)]
        odds=mul(invs[j],D) if I else []
        polys.append(list(map(str,eigen_coeffs(odds))))
    result["single_seam_normalized_polynomials"]=polys
    result["requested_coefficients"]=[]
    for raw in spec.get("sets",[]):
        S=sorted(raw)
        if any(type(j) is not int or not 1<=j<len(layers) for j in S) or len(set(S))!=len(S):
            raise ValueError("requested seams must be distinct 1-based integers")
        p=F(1);i=0
        while i<len(S):
            a=b=S[i];i+=1
            while i<len(S) and S[i]==b+1:
                b=S[i];i+=1
            D={b+1:F(1)}
            for j in range(b,a-1,-1):
                D[j]=sum(gamma[(j,h)]*D[h+1] for h in range(j,b+1))
            p*=D[a]
        result["requested_coefficients"].append({"set":S,"normalized_value":str(p),
                                                  "actual_value":str(p*f0)})
    return result


def example():
    return {"kind":"graph","vertices":4,
            "edges":[[0,1,"high",1],[0,2,"low",1],[1,2,"low",1],[2,3,"middle",1]],
            "groups":[["high"],["middle"],["low"]],"sets":[[],[1],[2],[1,2]]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--example",action="store_true")
    a=p.parse_args()
    try:print(json.dumps(example() if a.example else solve(json.load(sys.stdin)),indent=2))
    except (ValueError,KeyError,TypeError,ZeroDivisionError) as e:
        print(str(e),file=sys.stderr);raise SystemExit(2)
