#!/usr/bin/env python3
"""Exact low-dimensional polyhedral weighted least-squares certificate.
JSON: A, b, optional C and d for Cx <= d, weights (list of weight vectors),
optional mix and reference. Fractions as strings. Enumerates independent
active rows and interpolation bases; intended for small dimensions only.
"""
import json
import sys
from fractions import Fraction as F
from itertools import combinations


def frac(x):
    if isinstance(x,(float,bool)):
        raise ValueError("use exact integers or rational strings")
    return F(x)


def v(x): return tuple(map(frac,x))
def mat(x): return [v(r) for r in x]
def dot(x,y): return sum((a*b for a,b in zip(x,y)),F(0))
def norm(x): return max(map(abs,x),default=F(0))
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def fmt(x): return list(map(str,x))


def inverse(A):
    n=len(A)
    M=[list(r)+[F(i==j) for j in range(n)] for i,r in enumerate(A)]
    for i in range(n):
        k=next((k for k in range(i,n) if M[k][i]),None)
        if k is None:return None
        M[i],M[k]=M[k],M[i]
        z=M[i][i]
        M[i]=[x/z for x in M[i]]
        for j in range(n):
            if j!=i and M[j][i]:
                z=M[j][i]
                M[j]=[x-z*y for x,y in zip(M[j],M[i])]
    return [tuple(r[n:]) for r in M]


def rank(A,n):
    P={}
    for r in A:
        a=list(r)
        for j in sorted(P):
            if a[j]:
                z=a[j]
                a=[x-z*y for x,y in zip(a,P[j])]
        j=next((i for i in range(n) if a[i]),None)
        if j is not None:
            z=a[j]
            P[j]=[x/z for x in a]
    return len(P)


def active_sets(C,n):
    for k in range(min(len(C),n)+1):
        for J in combinations(range(len(C)),k):
            rows=[C[j] for j in J]
            if rank(rows,n)==k:
                yield J


def candidate(G,R,C,d,J):
    n=len(G);k=len(J)
    r=[C[j] for j in J]
    K=[tuple(G[i])+tuple(a[i] for a in r) for i in range(n)]
    K.extend(a+(F(0),)*k for a in r)
    H=inverse(K)
    assert H is not None
    b=tuple(R)+tuple(d[j] for j in J)
    return tuple(dot(h,b) for h in H[:n])


def solve(A,b,W,C,d):
    n=len(A[0])
    if len(W)!=len(A) or any(w<0 for w in W):
        raise ValueError("invalid nonnegative diagonal weights")
    G=[[sum((w*a[i]*a[j] for w,a in zip(W,A)),F(0)) for j in range(n)] for i in range(n)]
    if inverse(G) is None:
        raise ValueError("weighted design is not full rank")
    R=[sum((w*a[i]*z for w,a,z in zip(W,A,b)),F(0)) for i in range(n)]
    def loss(x): return sum((w*(dot(a,x)-z)**2 for w,a,z in zip(W,A,b)),F(0))
    best=None; opt=None
    for J in active_sets(C,n):
        x=candidate(G,R,C,d,J)
        if any(dot(a,x)>z for a,z in zip(C,d)):continue
        f=loss(x)
        if opt is None or f<opt:
            best=x;opt=f
    return best


def design_bound(A,b,C,d):
    n=len(A[0]); M=F(0); V=F(0); count=0
    for J in active_sets(C,n):
        k=len(J)
        for B in combinations(range(len(A)),n-k):
            Q=inverse([C[j] for j in J]+[A[j] for j in B])
            if Q is None:continue
            count+=1
            M=max(M,max(sum(map(abs,r[k:]),F(0)) for r in Q))
            y=tuple(d[j] for j in J)+tuple(b[j] for j in B)
            V=max(V,norm(tuple(dot(q,y) for q in Q)))
    if not count:
        raise ValueError("no design interpolation basis")
    return M,V,count


def analyze(spec):
    A=mat(spec["A"]); b=v(spec["b"])
    C=mat(spec.get("C",[])); d=v(spec.get("d",[]))
    if not A or not A[0] or len(A)!=len(b) or len(C)!=len(d):
        raise ValueError("inconsistent design or constraint size")
    n=len(A[0])
    if any(len(a)!=n for a in A+C):
        raise ValueError("inconsistent ambient dimensions")
    W=[v(w) for w in spec["weights"]]
    c=v(spec.get("mix",[1]*len(W)))
    if not W or len(c)!=len(W) or any(x<0 for x in c) or not sum(c):
        raise ValueError("invalid mixture")
    c=tuple(x/sum(c) for x in c)
    X=[solve(A,b,w,C,d) for w in W]
    if any(x is None for x in X):
        raise ValueError("empty constraint polyhedron")
    M,V,cnt=design_bound(A,b,C,d)
    Z=tuple(sum((s*w[j] for s,w in zip(c,W)),F(0)) for j in range(len(A)))
    x=solve(A,b,Z,C,d)
    ref=v(spec["reference"]) if "reference" in spec else X[0]
    if len(ref)!=n:
        raise ValueError("wrong reference dimension")
    J=[i for i,(a,r) in enumerate(zip(C,d))
       if any(w and dot(a,y)==r for w,y in zip(c,X))]
    C2=C+[tuple(-z for z in C[j]) for j in J]
    d2=d+tuple(-d[j] for j in J)
    I=[tuple(F(i==j) for i in range(n)) for j in range(n)]
    y=solve(I,ref,(F(1),)*n,C2,d2)
    out={"positions":[fmt(t) for t in X],"mixed_position":fmt(x),
         "mixed_weights":fmt(Z),"reference":fmt(ref),
         "reference_sample_radius":str(max(norm(sub(t,ref)) for t,w in zip(X,c) if w)),
         "data_lipschitz_bound":str(M),"all_position_radius":str(V),
         "enumerated_basis_count":cnt,"union_of_active_rows":J,
         "joint_face":None,"a_posteriori_mixture_bound":None,
         "observed_distance":str(norm(sub(x,ref)))}
    if y is None:
        return out
    delta=tuple(sum((a*w[e]*dot(row,sub(y,u)) for a,w,u in zip(c,W,X)),F(0))/Z[e] if Z[e]
                else F(0) for e,row in enumerate(A))
    actual=solve(A,tuple(a+b for a,b in zip(b,delta)),Z,C,d)
    assert actual==y
    bound=norm(sub(y,ref))+M*norm(delta)
    assert norm(sub(x,ref))<=bound
    out.update(joint_face=fmt(y),response_shift=fmt(delta),
               a_posteriori_mixture_bound=str(bound))
    return out


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"A":[[1,0],[0,1]],"b":[2,1],
                          "C":[[-1,0],[0,-1],[1,1]],"d":[0,0,1],
                          "weights":[[1,3],[2,3]]}))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))
