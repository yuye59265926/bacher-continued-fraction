"""A272: weak-coupling passive rigidity certificates, unit port weights.

Depends on A269 rational solution and inertia. Provides exact small partition
enumeration, tangent feasibility / constant-term pencil checking, and a closed
form 3-port calibration. Does not solve the general tangent SDP.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path
import importlib.util
import sys

NAME="short_spectral_certificate"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(
        NAME,Path(__file__).with_name("t-tool-2026-short-spectral-certificate.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from short_spectral_certificate import inertia,_solve


def _mat(P):
    A=tuple(tuple(map(F,r)) for r in P)
    if not A or any(len(r)!=len(A) for r in A):
        raise ValueError("nonempty square matrix required")
    return A


def _mul(A,B):
    return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in zip(*B)) for r in A)


def _I(n):
    return tuple(tuple(F(i==j) for j in range(n)) for i in range(n))


def _sub(A,B):
    return tuple(tuple(x-y for x,y in zip(r,s)) for r,s in zip(A,B))


def _scale(A,f):
    return tuple(tuple(f*x for x in r) for r in A)


def _sym(A):
    return tuple(zip(*A))==A


def _proj(P):
    P=_mat(P)
    if not _sym(P) or _mul(P,P)!=P or any(sum(r)!=1 for r in P):
        raise ValueError("requires a symmetric orthogonal projector fixing constants")
    return P


def _lap(M):
    M=_mat(M)
    n=len(M)
    if (not _sym(M) or any(sum(r)!=0 for r in M)
        or any(M[i][j]>0 for i in range(n) for j in range(i))
        or inertia(M)!=(n-1,1,0)):
        raise ValueError("requires a connected Laplacian")
    return M


def partitions(n,k):
    if not 1<=k<=n:
        raise ValueError("invalid partition dimensions")
    def rec(groups,j):
        if len(groups)+(n-j)<k:
            return
        if j==n:
            if len(groups)==k:
                yield tuple(map(tuple,groups))
            return
        for h in groups:
            h.append(j)
            yield from rec(groups,j+1)
            h.pop()
        if len(groups)<k:
            groups.append([j])
            yield from rec(groups,j+1)
            groups.pop()
    return rec([],0)


def partition_projector(n,groups):
    p=[[F(0)]*n for _ in range(n)]
    seen=set()
    for group in groups:
        g=tuple(group)
        if not g or len(set(g))!=len(g) or any(not 0<=v<n or v in seen for v in g):
            raise ValueError("invalid partition")
        seen.update(g)
        for u in g:
            for v in g:
                p[u][v]=F(1,len(g))
    if len(seen)!=n:
        raise ValueError("partition does not span vertices")
    return tuple(map(tuple,p))


def nearest_partition(P):
    """Exact small-n enumeration; returns (squared Frobenius distance, blocks)."""
    P=_proj(P)
    n=len(P)
    k=int(sum(P[i][i] for i in range(n)))
    def d(g):
        X=partition_projector(n,g)
        return sum((x-y)**2 for r,s in zip(P,X) for x,y in zip(r,s))
    return min((d(g),g) for g in partitions(n,k))


def passive_test(M,t,P):
    """Exact normalized passivity of a given projector at positive t."""
    P,M=_proj(P),_lap(M)
    t=F(t)
    n=len(P)
    if len(M)!=n or t<0:
        raise ValueError("invalid parameters")
    I=_I(n);H=_mul(_mul(P,M),P)
    K=tuple(tuple(a+t*b for a,b in zip(r,s)) for r,s in zip(I,H))
    G=_solve(K,P)
    return all(x>=0 for r in G for x in r)


def feasible_tangent(M,groups,Z):
    M,Z=_lap(M),_mat(Z)
    groups=tuple(tuple(g) for g in groups)
    P=partition_projector(len(M),groups)
    if len(Z)!=len(M) or not _sym(Z) or any(sum(r)!=0 for r in Z):
        return False
    if _sub(_mul(P,Z),_sub(Z,_mul(Z,P))) != _scale(Z,0):
        return False
    W=_mul(_mul(P,M),P)
    membership={v:i for i,g in enumerate(groups) for v in g}
    return all(Z[i][j]>=W[i][j] for i in range(len(M)) for j in range(i)
               if membership[i]!=membership[j])


def _kernel(A):
    B=list(map(list,A))
    n=len(B)
    used=[]
    top=0
    for j in range(n):
        pivot=next((i for i in range(top,n) if B[i][j]),None)
        if pivot is None:
            continue
        B[top],B[pivot]=B[pivot],B[top]
        d=B[top][j]
        B[top]=[x/d for x in B[top]]
        for i in range(n):
            if i!=top and B[i][j]:
                z=B[i][j]
                B[i]=[x-z*y for x,y in zip(B[i],B[top])]
        used.append(j)
        top+=1
    out=[]
    for j in range(n):
        if j in used:
            continue
        v=[F(0)]*n
        v[j]=1
        for i,k in enumerate(used):
            v[k]=-B[i][j]
        out.append(tuple(v))
    return tuple(out)


@dataclass(frozen=True)
class ConstantPencil:
    gram: tuple
    derivative: tuple

    def count_above(self,threshold):
        f=F(threshold)
        return inertia(tuple(tuple(f*a-b for a,b in zip(r,s))
                       for r,s in zip(self.gram,self.derivative)))[2]


def constant_pencil(M,groups,Z,leading):
    """Exact directional constant-term pencil at known rational top leading f.

    Reject if f is not the top generalized eigenvalue or Z not feasible
    tangent. The directional constant is the largest eigenvalue of this small
    pencil. Not an optimizer over all feasible Z.
    """
    M,Z=_lap(M),_mat(Z)
    groups=tuple(tuple(g) for g in groups)
    n=len(M)
    f=F(leading)
    P=partition_projector(n,groups)
    if not feasible_tangent(M,groups,Z):
        raise ValueError("infeasible first-order tangent")
    K=tuple(tuple(a-b-c*f for a,b,c in zip(r,s,u)) for r,s,u in zip(_I(n),P,M))
    k0=tuple(tuple(r[:-1]) for r in K[:-1])
    if inertia(k0)[0] or not inertia(k0)[1]:
        raise ValueError("leading is not the top eigenvalue")
    E=tuple(v+(F(0),) for v in _kernel(k0))
    PMP=_mul(_mul(P,M),P)
    M2=_mul(M,M)
    H=tuple(tuple(x-y+f*z for x,y,z in zip(r,s,u)) for r,s,u in zip(PMP,Z,M2))
    def restrict(A):
        return _mul(_mul(E,A),tuple(zip(*E)))
    return ConstantPencil(restrict(M),restrict(H))


@dataclass(frozen=True)
class Three:
    leading: F
    hard_constant: F
    passive_constant: F
    hard_factor: F
    passive_factor: F
    minimum_b_sq: F


def three_ports(p,q,t):
    """Symmetric path+chord base with positive eigenvalues 0<p<q<=3p.

    Three equal port weights, retain constant and one free mode. Endpoint
    reflection allows slope b>=0 for (1+b,-2b,-1+b).
    """
    p,q,t=map(F,(p,q,t))
    if not 0<p<q<=3*p or t<=0:
        raise ValueError("require 0<p<q<=3p and positive scale")
    A=1+t*p
    B=1+t*q
    w=max(F(0),(1-2*t*p)/(9+6*t*q))
    def rho(x):
        return 1+(B*x/p+A/q)/(t*(A+B*x))
    f=1/(4*p)+3/(4*q)
    d_h=1+(q/(3*p)+p/q-f*(p+q/3))*F(3,4)
    d_p=d_h-(1/p-1/q)*F(9,16)*(2*p/3+2*q/9)
    return Three(f,d_h,d_p,rho(F(1,3)),rho(3*w),w)
