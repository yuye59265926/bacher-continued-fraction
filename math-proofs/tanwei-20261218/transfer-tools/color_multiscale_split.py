#!/usr/bin/env python3
"""Exact covariance-color partition certificates for hybrid local limits.

  python3 color_multiscale_split.py --example
  python3 color_multiscale_split.py < spec.json

Input: {"weights":[[0,...],...], "labels":[...], "partition":[[...],...]}.
Weights are exact nonnegative symmetric overlap weights w_ij (diagonal zero).
Labels and partition are optional; without an explicit partition, all distinct
edge-threshold hybrid candidates are returned. An overlap graph certificate
does not assert a determinant model exists. If the graph came from such a
model, qualifying records give the error for comparing the joint law to the
product of its actual fast and slow laws, in units of the fast central density.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations
from math import isqrt,prod
import json
import sys
if hasattr(sys,"set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def rat(x):
    if type(x) not in (str,int,F):
        raise ValueError("expect exact integers or fraction strings")
    return F(x)


def parse(spec):
    W=[[rat(x) for x in row] for row in spec["weights"]]
    k=len(W)
    if not 2<=k<=30 or any(len(row)!=k for row in W):
        raise ValueError("weight matrix size 2..30 required")
    if any(W[i][j]!=W[j][i] or W[i][j]<0 or (i==j and W[i][j])
           for i in range(k) for j in range(k)):
        raise ValueError("weights must be symmetric nonnegative and diagonal zero")
    labels=spec.get("labels",[str(i) for i in range(k)])
    if len(labels)!=k or any(type(t) is not str or not t for t in labels) or len(set(labels))!=k:
        raise ValueError("unique nonempty string labels required")
    return W,labels


def psd(A):
    A=[row[:] for row in A]
    while A:
        if any(A[i][i]<0 for i in range(len(A))): return False
        k=next((i for i in range(len(A)) if A[i][i]>0),None)
        if k is None: return not any(x for row in A for x in row)
        ids=[i for i in range(len(A)) if i!=k]
        A=[[A[i][j]-A[i][k]*A[k][j]/A[k][k] for j in ids] for i in ids]
    return True


def inverse_det(A):
    n=len(A)
    M=[row[:]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    det=F(1)
    for i in range(n):
        j=next((j for j in range(i,n) if M[j][i]),None)
        if j is None: return None,F(0)
        if j!=i:
            M[i],M[j]=M[j],M[i];det=-det
        a=M[i][i];det*=a
        M[i]=[x/a for x in M[i]]
        for j in range(n):
            if j!=i and M[j][i]:
                b=M[j][i];M[j]=[x-b*y for x,y in zip(M[j],M[i])]
    return [r[n:] for r in M],det


def lower_eigen(A,J):
    lo=1/sum(J[i][i] for i in range(len(J)))
    hi=min(A[i][i] for i in range(len(A)))
    for _ in range(10):
        h=(lo+hi)/2
        if psd([[x-h*(i==j) for j,x in enumerate(row)] for i,row in enumerate(A)]):
            lo=h
        else:
            hi=h
    return lo


def components(W,threshold,inclusive=False):
    groups=list(range(len(W)))
    for i,j in combinations(range(len(W)),2):
        if W[i][j]>threshold or inclusive and W[i][j]==threshold:
            old,new=groups[i],groups[j];groups=[new if x==old else x for x in groups]
    return sorted(tuple(i for i,x in enumerate(groups) if x==t) for t in set(groups))


def sqrt_upper(x):
    if x==0: return F(0)
    s=10**9
    n=isqrt(int(x*s*s))
    out=F(n,s)
    return out if out*out>=x else F(n+1,s)


def multiplier(k,d,S,L):
    if S==0: return F(0)
    J=32*2**d*(1+2*d);W=d*(3*k)**d
    main=J*(S*sqrt_upper(1/L)+sqrt_upper(S/L))
    tail=2*W*(1+L/(16000*d**3))**(-16)
    return main+tail


def certify(W,labels,partition):
    k=len(W)
    if sorted(i for a in partition for i in a)!=list(range(k)) or any(not a for a in partition):
        raise ValueError("partition must cover colors once and every group must be nonempty")
    d=k-len(partition)
    if d<1 or len(partition)<2:
        raise ValueError("hybrid requires at least one fast and one slow coordinate")
    index={i:j for j,a in enumerate(partition) for i in a}
    S=sum(W[i][j] for i,j in combinations(range(k),2) if index[i]!=index[j])
    dets=[];Ls=[]; anchors=[]
    for a in partition:
        anchor=a[-1];anchors.append(labels[anchor])
        Fidx=a[:-1]
        if not Fidx: continue
        G=[[(sum(W[i][p] for p in a) if i==j else -W[i][j]) for j in Fidx] for i in Fidx]
        J,det=inverse_det(G)
        if J is None:
            return {"partition":[[labels[i] for i in a] for a in partition],
                    "qualified":False,"reason":"a non-singleton block is internally disconnected",
                    "cross_total":str(S)}
        dets.append(det);Ls.append(lower_eigen(G,J))
    L=min(Ls)
    result={"partition":[[labels[i] for i in a] for a in partition],
            "anchors":anchors,"fast_dimension":d,"slow_dimension":len(partition)-1,
            "cross_total":str(S),"fast_eigenvalue_lower":str(L),
            "det_internal_covariance":str(prod(dets)),
            "threshold_recovery_certified":L>(k-1)*S,
            "qualified":L>=1}
    if L>=1:
        result["decoupling_error_multiplier_upper"]=str(multiplier(k,d,S,L))
        result["rough_scale_score"]=str(S*sqrt_upper(1/L)+sqrt_upper(S/L))
    return result


def solve(spec):
    W,labels=parse(spec);k=len(W)
    if "partition" in spec:
        mapping={s:i for i,s in enumerate(labels)}
        return certify(W,labels,[tuple(mapping[i] for i in a) for a in spec["partition"]])
    vals=sorted({W[i][j] for i,j in combinations(range(k),2) if W[i][j]>0},reverse=True)
    prior=None;ans=[]
    for level in vals:
        P=components(W,level,True)
        if 1<len(P)<k and P!=prior:
            out=certify(W,labels,P)
            out["inclusive_edge_threshold"]=str(level)
            ans.append(out)
        prior=P
    return {"candidates":ans,"labels":labels}


def example():
    return {"weights":[[0,200,0,0],[200,0,"1/4",0],[0,"1/4",0,300],[0,0,300,0]],
            "labels":["A","B","C","D"]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example",action="store_true")
    args=p.parse_args()
    try:
        print(json.dumps(example() if args.example else solve(json.load(sys.stdin)),indent=2))
    except (ValueError,TypeError,KeyError,ZeroDivisionError) as e:
        print(str(e),file=sys.stderr)
        raise SystemExit(2)
