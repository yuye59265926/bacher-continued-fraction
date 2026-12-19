"""Exact involutory time-reversal memory: constructor and rational audit.

Dependencies: reset_memory.py (A66, small rational linear algebra)
and reversible_memory.py (A62, incremental basis routine).
    python twisted_memory.py build 5
Audit a JSON file containing P, pi, labels, and involution tau.
Deterministic label must be invariant under tau. Involutory detailed
balance is tested; ordinary reversibility is not assumed.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
import json
from reset_memory import _solve, dot, audit as reset_audit
from reversible_memory import _add


def build(k):
    if not isinstance(k,int) or k<2:
        raise ValueError("need integer k>=2")
    swaps=(k-1)//2
    tau=[i^1 if i<2*swaps else i for i in range(k+1)]
    def B(x,y):
        return sum(x[i]*y[tau[i]] for i in range(k))
    H=100*k
    L=1+Q(isqrt(k*H*H)+1,H)
    t=(L-Q(k-1)/L)/2
    D=(L+Q(k-1)/L)/2
    u=[Q(1)]*(k-1)+[t]
    one=[Q(1)]*k
    assert 1<t<=1+Q(1,H) and B(u,u)==D*D
    z=u[:]
    z[-1]-=D
    d=B(z,z)
    def reflect(x):
        s=2*B(z,x)/d
        return [y-s*v for y,v in zip(x,z)]
    indices=list(range(0,2*swaps,2))
    if k%2==0:
        indices.append(k-2)
    indices+=list(reversed(range(1,2*swaps,2)))
    b=[reflect([Q(i==j) for i in range(k)]) for j in indices]
    F=tuple(zip(u,*b))
    cols=[]
    for i in range(k):
        coord=_solve(F,[Q(i==j) for j in range(k)])
        cols.append([sum(coord[j+1]*b[j-1][p] for j in range(1,k-1)) for p in range(k)])
    N=list(zip(*cols))
    lam=1-Q(1,2*k)
    A=[[lam*x*y/(D*D) for y in u] for x in u]
    margin=min(min(map(min,A)),1-max(map(sum,A)),sum(map(sum,A))-(k-1))
    if margin<=0:
        raise ArithmeticError("strict rank-one margins failed")
    eps=margin/(4*(1+sum(abs(x) for row in N for x in row)))
    A=[[a+eps*n for a,n in zip(v,w)] for v,w in zip(A,N)]
    c=[1-sum(row) for row in A]
    r=[1-sum(col) for col in zip(*A)]
    P=[row+[x] for row,x in zip(A,c)]+[r+[1-sum(r)]]
    return P,[Q(1,k+1)]*(k+1),[0]*k+[1],tau


def inertia(M):
    M=[list(row) for row in M]
    pos=neg=0
    while M:
        i=next((i for i in range(len(M)) if M[i][i]),None)
        if i is None:
            pair=next(((i,j) for i,j in combinations(range(len(M)),2) if M[i][j]),None)
            if pair is None:
                return pos,neg,len(M)
            i,j=pair
            # Congruence replacing e_i by e_i+e_j.
            for l in range(len(M)):
                M[i][l]+=M[j][l]
            for l in range(len(M)):
                M[l][i]+=M[l][j]
        p=M[i][i]
        pos+=p>0
        neg+=p<0
        keep=[j for j in range(len(M)) if j!=i]
        M=[[M[j][l]-M[j][i]*M[i][l]/p for l in keep] for j in keep]
    return pos,neg,0


def verify(P,pi,labels,tau):
    P=tuple(tuple(map(Q,row)) for row in P)
    pi=tuple(map(Q,pi));labels=tuple(labels);tau=tuple(tau)
    n=len(P)
    if (not n or len(pi)!=n or len(labels)!=n or sorted(tau)!=list(range(n))
        or any(tau[tau[i]]!=i or labels[tau[i]]!=labels[i] or pi[tau[i]]!=pi[i] for i in range(n))
        or min(pi)<=0 or sum(pi)!=1 or any(len(row)!=n or min(row)<0 or sum(row)!=1 for row in P)):
        raise ValueError("invalid stochastic data or label-preserving involution")
    if any(pi[i]*P[i][j]!=pi[j]*P[tau[j]][tau[i]] for i in range(n) for j in range(n)):
        raise ValueError("involutory detailed balance fails")
    return P,pi,labels,tau


def twisted_audit(P,pi,labels,tau):
    P,pi,labels,tau=verify(P,pi,labels,tau)
    n=len(P)
    symbols=tuple(dict.fromkeys(labels))
    def step(a,v):
        return tuple(dot(row,v) if a==b else Q(0) for row,b in zip(P,labels))
    def B(x,y):
        return sum(pi[i]*x[i]*y[tau[i]] for i in range(n))
    ones={a:tuple(Q(a==b) for b in labels) for a in symbols}
    basis={a:[ones[a]] for a in symbols}
    piv={a:{} for a in symbols}
    todo=list(ones.items())
    for a in symbols:
        _add(piv[a],ones[a])
    for b,v in todo:
        for a in symbols:
            y=step(a,v)
            if _add(piv[a],y):
                basis[a].append(y)
                todo.append((a,y))
    red={};gram={};sig={}
    for a,V in basis.items():
        pivot={}
        red[a]=[x for x in V if _add(pivot,[B(x,y) for y in V])]
        gram[a]=[[B(x,y) for y in red[a]] for x in red[a]]
        sig[a]=inertia(gram[a])[:2]
    slots={a:tuple(combinations(range(len(red[a])),2)) for a in symbols}
    D=sum(map(len,slots.values()))
    ep=sum(p*(p-1)//2+q*(q-1)//2 for p,q in sig.values())
    en=D-ep
    result=dict(raw_dimensions=[len(basis[a]) for a in symbols],
                quotient_signatures=[sig[a] for a in symbols],
                exterior_signature=(ep,en))
    if not D:
        def p_a(a):
            return dot(pi,ones[a])
        iid=all(dot(pi,step(a,ones[b]))==p_a(a)*p_a(b) for a in symbols for b in symbols)
        return dict(result,order=0 if iid else 1,filtration=[0])
    transfer={}
    for a in symbols:
        for b in symbols:
            if not slots[a] or not slots[b]:
                continue
            cols=[_solve(gram[a],[B(x,step(a,y)) for x in red[a]]) for y in red[b]]
            M=tuple(zip(*cols))
            transfer[a,b]=[[M[i][s]*M[j][t]-M[i][t]*M[j][s] for s,t in slots[b]]
                            for i,j in slots[a]]
    E={a:[[Q(i==j) for j in range(len(slots[a]))] for i in range(len(slots[a]))] for a in symbols}
    dims=[D]
    while dims[-1]:
        nex={a:[] for a in symbols}
        for a in symbols:
            piv={}
            for b in symbols:
                if (a,b) in transfer:
                    for v in E[b]:
                        y=[dot(row,v) for row in transfer[a,b]]
                        if _add(piv,y):
                            nex[a].append(y)
        d=sum(map(len,nex.values()))
        if d==dims[-1]:
            return dict(result,order="infinite",filtration=dims+[d])
        dims.append(d)
        E=nex
    return dict(result,order=len(dims),filtration=dims,
                finite_bound=min(D+1,2*min(ep,en)+2))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("build","audit"))
    p.add_argument("arg")
    a=p.parse_args()
    try:
        if a.mode=="build":
            P,pi,labels,tau=build(int(a.arg))
            out=dict(P=P,pi=pi,labels=labels,tau=tau,
                     audit=reset_audit(P))
        else:
            with open(a.arg,encoding="utf-8") as f:
                out=twisted_audit(**json.load(f,parse_float=str))
        print(json.dumps(out,default=str))
    except (ValueError,ZeroDivisionError,OSError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
