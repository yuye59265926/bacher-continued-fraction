"""A268: exit-state ratio geometry and exact reversible lumping center.

Input Q (irreducible reflected chain) and leaks s with 0<=s[i]<=Q[i][i].
Reported optimal weights are proportional to square roots of weight_sq.
The formula certifies the center only if the trace on the leak set is reversible.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def _solve(A,B):
    # Rational solve with multiple right sides.
    n=len(A)
    W=[list(a)+list(b) for a,b in zip(A,B)]
    for i in range(n):
        j=next((j for j in range(i,n) if W[j][i]),None)
        if j is None:
            raise ValueError("singular system")
        W[i],W[j]=W[j],W[i]
        z=W[i][i]
        W[i]=[v/z for v in W[i]]
        for j in range(n):
            if i!=j and W[j][i]:
                a=W[j][i]
                W[j]=[x-a*y for x,y in zip(W[j],W[i])]
    return tuple(tuple(row[n:]) for row in W)


@dataclass(frozen=True)
class Center:
    factor_sq: F
    weight_sq: tuple
    diameter_pairs: tuple       # original state labels
    unique: bool
    gauge_slack_sq: tuple        # q/q* ratios have squared bound in both directions
    ground_conductance: tuple
    ground_resistance: tuple
    pair_resistance: tuple
    stationary_factor: F


@dataclass(frozen=True)
class Geometry:
    leaks: tuple
    trace: tuple
    trace_stationary: tuple
    exit_rows: tuple
    nominal_leak_weights: tuple
    hit_before_exit: tuple
    ratio_edges: tuple
    trace_reversible: bool
    center: object = None


def model(Q,s):
    Q=tuple(tuple(map(F,row)) for row in Q)
    s=tuple(map(F,s))
    n=len(Q)
    if (not n or len(s)!=n or any(len(row)!=n or min(row)<0 or sum(row)!=1 for row in Q)
        or not any(s) or any(v<0 or v>Q[i][i] for i,v in enumerate(s))):
        raise ValueError("invalid reflecting model")
    for reverse in (False,True):
        known={0}
        todo=[0]
        while todo:
            v=todo.pop()
            for i in range(n):
                if i not in known and (Q[i][v] if reverse else Q[v][i])>0:
                    known.add(i)
                    todo.append(i)
        if len(known)!=n:
            raise ValueError("reflecting chain must be irreducible")
    U=tuple(i for i in range(n) if s[i])
    M=tuple(i for i in range(n) if not s[i])
    k=len(U)
    C=_solve([[F(i==j)-Q[i][j] for j in M] for i in M],[[Q[i][v] for v in U] for i in M])
    T=tuple(tuple(Q[u][v]+sum(Q[u][x]*C[i][j] for i,x in enumerate(M))
                  for j,v in enumerate(U)) for u in U)
    A=[[T[j][i]-int(i==j) for j in range(k)] for i in range(k)]
    A[-1]=[F(1)]*k
    pi=tuple(row[0] for row in _solve(A,[[F(0)] for _ in range(k-1)]+[[F(1)]]))
    kill=tuple(pi[i]*s[u] for i,u in enumerate(U))
    nu=tuple(v/sum(kill) for v in kill)
    G=_solve([[F(i==j)-T[i][j]+(s[u] if i==j else 0) for j in range(k)]
        for i,u in enumerate(U)], [[s[u] if i==j else F(0) for j in range(k)]
        for i,u in enumerate(U)])
    rows=dict(zip(U,G))
    for i,v in enumerate(M):
        rows[v]=tuple(sum(p*G[j][l] for j,p in enumerate(C[i])) for l in range(k))
    rows=tuple(rows[i] for i in range(n))
    hit=tuple(tuple(G[i][j]/G[j][j] for j in range(k)) for i in range(k))
    D=tuple(tuple(G[i][i]/G[i][j] for j in range(k)) for i in range(k))
    rev=all(pi[i]*T[i][j]==pi[j]*T[j][i] for i in range(k) for j in range(k))
    center=None
    if rev:
        squared=tuple(tuple(D[i][j]*D[j][i] for j in range(k)) for i in range(k))
        diam=max(max(row) for row in squared)
        pairs=tuple((U[i],U[j]) for i in range(k) for j in range(i+1,k) if squared[i][j]==diam)
        visited={0}
        todo=[0]
        while todo:
            i=todo.pop()
            for j in range(k):
                if j not in visited and squared[i][j]==diam:
                    visited.add(j)
                    todo.append(j)
        W=tuple(tuple(G[i][j]/kill[j] for j in range(k)) for i in range(k))
        res=tuple(tuple(W[i][i]+W[j][j]-W[i][j]-W[j][i] for j in range(k))
                   for i in range(k))
        norm=tuple(nu[i]*G[i][i] for i in range(k))
        center=Center(diam,norm,pairs,len(visited)==k,
            tuple(tuple(diam/x for x in r) for r in squared),
            kill,tuple(W[i][i] for i in range(k)),res,
            max(D[i][j]*nu[j]/nu[i] for i in range(k) for j in range(k)))
    return Geometry(U,T,pi,rows,nu,hit,D,rev,center)
