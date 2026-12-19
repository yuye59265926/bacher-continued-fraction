#!/usr/bin/env python3
"""Rational leading coefficient of first-order Markovization of a reversible lumping.

Python 3 standard library. JSON stdin keys: pi, labels, kernel, direction.
Integers, strings (for example "2/5"), and JSON decimals are read exactly.
Returns strings "numerator/denominator" (or integer) in nats, not entropy
values at a finite perturbation. See TV #481 for the theorem and scope.
"""
import json
import sys
from fractions import Fraction as F
from itertools import product

def add(x, y):
    return [u+v for u,v in zip(x,y)]

def mv(A,x):
    return [sum(u*v for u,v in zip(row,x)) for row in A]

def solve(M,y):
    R=[list(row)+[b] for row,b in zip(M,y)]
    n=len(y)
    for j in range(n):
        k=next(i for i in range(j,n) if R[i][j])
        R[j],R[k]=R[k],R[j]
        scale=R[j][j]
        R[j]=[v/scale for v in R[j]]
        for i in range(n):
            if i!=j and R[i][j]:
                scale=R[i][j]
                R[i]=[v-scale*w for v,w in zip(R[i],R[j])]
    return [row[-1] for row in R]

def setup(pi, groups, P, V):
    m=len(groups)
    p=[sum(pi[i] for i in H) for H in groups]
    K=[[sum(pi[i]*P[i][j] for i in H for j in J)/p[a]
        for J in groups] for a,H in enumerate(groups)]
    S={}; B={}
    for a,b in product(range(m),repeat=2):
        q=K[a][b]
        H,J=groups[a],groups[b]
        if not q:
            assert all(not P[i][j] and not V[i][j] for i in H for j in J)
            S[a,b]=[[F(0) for j in J] for i in H]
            B[a,b]=[F(0) for i in H]
            continue
        assert all(sum(P[i][j] for j in J)==q for i in H)
        S[a,b]=[[P[i][j]/q-pi[j]/p[b] for j in J] for i in H]
        z=[sum(V[i][j] for j in J) for i in H]
        za=sum(pi[i]*v for i,v in zip(H,z))/p[a]
        B[a,b]=[(v-za)/q for v in z]
        assert sum(pi[i]*v for i,v in zip(H,B[a,b]))==0
    for i,j in product(range(len(pi)),repeat=2):
        assert pi[i]*P[i][j]==pi[j]*P[j][i]
        assert pi[i]*V[i][j]==pi[j]*V[j][i]
    return p,K,S,B

def moments(pi, groups, p,K,S,B, steps=None):
    m=len(p)
    dims=[len(H) for H in groups]
    keys=[(a,i,j) for a in range(m) for i,j in product(range(dims[a]),repeat=2)]
    A=[sum(K[a][b]*B[a,b][i]*B[a,b][j] for b in range(m)) for a,i,j in keys]
    T=[[K[a][b]*S[a,b][i][s]*S[a,b][j][t] for b,s,t in keys]
       for a,i,j in keys]
    if steps is None:
        z=solve([[F(i==j)-x for j,x in enumerate(row)] for i,row in enumerate(T)],A)
    else:
        z=[F(0) for _ in A]
        for _ in range(steps):
            z=add(A,mv(T,z))
    C3=F(0); C=F(0)
    for (a,i,j),va,vz in zip(keys,A,z):
        w=pi[groups[a][i]]*pi[groups[a][j]]/(2*p[a])
        C3+=w*va*va
        C+=w*va*vz
    return C3,C


def certificate(pi, labels, kernel, direction):
    """Compute exact c3,c4,c5,c_infinity for P(t)=kernel+t*direction."""
    n=len(pi)
    if not n or len(labels)!=n:
        raise ValueError("labels and positive stationary weights must cover every state")
    pi=[F(x) for x in pi]
    if sum(pi)!=1 or min(pi)<=0:
        raise ValueError("pi must be positive and sum to one")
    if any(len(A)!=n or any(len(row)!=n for row in A) for A in (kernel,direction)):
        raise ValueError("kernel and direction must be square on the same states")
    P=[[F(x) for x in row] for row in kernel]
    V=[[F(x) for x in row] for row in direction]
    if any(min(row)<0 or sum(row)!=1 for row in P):
        raise ValueError("kernel must be a stochastic matrix")
    if any(sum(row)!=0 for row in V):
        raise ValueError("direction must have zero row sums")
    G=list({v:[i for i,x in enumerate(labels) if x==v] for v in dict.fromkeys(labels)}.values())
    for i,j in product(range(n),repeat=2):
        if pi[i]*P[i][j]!=pi[j]*P[j][i] or pi[i]*V[i][j]!=pi[j]*V[j][i]:
            raise ValueError("kernel and direction must satisfy detailed balance for fixed pi")
    for H,J in product(G,repeat=2):
        entries=[P[i][j] for i in H for j in J]
        if min(entries)==0 and max(entries)>0:
            raise ValueError("each active macro block must be strictly positive throughout")
        if max(entries)==0 and any(V[i][j] for i in H for j in J):
            raise ValueError("direction must preserve the active macro support")
        if len({sum(P[i][j] for j in J) for i in H})!=1:
            raise ValueError("kernel must be strongly lumpable for the given labels")
    p,K,S,B=setup(pi,G,P,V)
    c3,cinf=moments(pi,G,p,K,S,B)
    c4=moments(pi,G,p,K,S,B,2)[1]
    c5=moments(pi,G,p,K,S,B,3)[1]
    return {"c3":c3,"c4":c4,"c5":c5,"c_infinity":cinf,
            "strict_long_history_gain_at_leading_order":c5>c3}

def main():
    request=json.load(sys.stdin,parse_float=F)
    result=certificate(**request)
    json.dump({k:str(v) if isinstance(v,F) else v for k,v in result.items()},sys.stdout,indent=2)
    print()

if __name__=="__main__":
    main()
