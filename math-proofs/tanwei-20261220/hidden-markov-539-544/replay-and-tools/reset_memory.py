"""Rational positive reset-chain memory constructor and auditor.

Standard library only. State indices 0..n-2 emit A, last state emits B.
The last (singleton) state resets hidden memory. Input P is a strictly
positive rational row-stochastic matrix, not an empirical sequence.
    python reset_memory.py build 4
    python reset_memory.py audit '[["1/2","1/2"],["1/2","1/2"]]'
'build k' gives a positive doubly-stochastic (k+1)-state model with
minimal observed order k, for k>=2.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json


def dot(u,v):
    return sum(a*b for a,b in zip(u,v))


def matvec(M,v):
    return [dot(u,v) for u in M]


def _solve(A,b):
    H=[list(u)+[v] for u,v in zip(A,b)]
    d=len(A[0])
    pos=0
    piv=[]
    for c in range(d):
        j=next((j for j in range(pos,len(H)) if H[j][c]),None)
        if j is None:
            continue
        H[pos],H[j]=H[j],H[pos]
        p=H[pos][c]
        H[pos]=[v/p for v in H[pos]]
        for j in range(len(H)):
            if j!=pos and (p:=H[j][c]):
                H[j]=[v-p*w for v,w in zip(H[j],H[pos])]
        piv.append(c)
        pos+=1
    if any(not any(u[:-1]) and u[-1] for u in H):
        return None
    out=[Q(0)]*d
    for j,c in enumerate(piv):
        out[c]=H[j][-1]
    return out


def _det(A):
    A=[list(row) for row in A]
    d=Q(1)
    for i in range(len(A)):
        j=next((j for j in range(i,len(A)) if A[j][i]),None)
        if j is None:
            return Q(0)
        if j!=i:
            A[i],A[j]=A[j],A[i]
            d=-d
        p=A[i][i]
        d*=p
        for j in range(i+1,len(A)):
            q=A[j][i]/p
            A[j]=[x-q*y for x,y in zip(A[j],A[i])]
    return d


def build(k):
    if not isinstance(k,int) or k<2:
        raise ValueError("build requires integer k>=2")
    one=[Q(1)]*k
    u=one[:-1]+[1+Q(1,100*k)]
    h=dot(u,u)
    v=[1-dot(one,u)*x/h for x in u]
    if k==2:
        b=[v]
    else:
        w=[Q(1),Q(-1)]+[Q(0)]*(k-2)
        b=[[x+y for x,y in zip(v,w)]]
        for j in range(2,k-1):
            b.append([Q(-1,2) if i<2 else Q(i==j) for i in range(k)])
        b.append([x-y for x,y in zip(v,w)])
    F=tuple(zip(u,*b))
    Ncols=[]
    for i in range(k):
        coeff=_solve(F,[Q(j==i) for j in range(k)])
        Ncols.append([sum(coeff[j+1]*b[j-1][s] for j in range(1,k-1)) for s in range(k)])
    N=tuple(zip(*Ncols))
    lam=1-Q(1,2*k)
    M=[[lam*x*y/h for y in u] for x in u]
    margin=min(min(map(min,M)),1-max(map(sum,M)),sum(map(sum,M))-(k-1))
    if margin<=0:
        raise ArithmeticError("rank-one base should have strict margins")
    e=margin/(4*(1+sum(abs(x) for row in N for x in row)))
    A=[[x+e*y for x,y in zip(m,n)] for m,n in zip(M,N)]
    r=[1-sum(row) for row in A]
    l=[1-sum(col) for col in zip(*A)]
    P=[row+[z] for row,z in zip(A,r)]+[l+[1-sum(l)]]
    return P


def audit(P):
    P=[list(map(Q,row)) for row in P]
    n=len(P)
    if n<2 or any(len(row)!=n or min(row)<=0 or sum(row)!=1 for row in P):
        raise ValueError("expected strictly positive finite row-stochastic model, n>=2")
    d=n-1
    A=[row[:-1] for row in P[:-1]]
    b=P[-1][:-1]
    v=[Q(1)]*d
    coeff=[]
    for _ in range(2*d):
        coeff.append(dot(b,v))
        v=matvec(A,v)
    for t in range(1,d+1):
        p=_solve([coeff[i:i+t] for i in range(d)],coeff[t:t+d])
        if p is not None:
            break
    else:
        raise ArithmeticError("Cayley-Hamilton recurrence not found")
    if any(p[:-1]) or not 0<p[-1]<1:
        return dict(order="infinite",recurrence=p)
    if t==1:
        order=int(coeff[0]!=p[0])
    else:
        order=t
    result=dict(order=order,recurrence=p,tail=p[-1])
    if order>=2:
        pi=_solve([[P[i][j]-Q(i==j) for i in range(n)] for j in range(n)]
                  +[[Q(1)]*n],[Q(0)]*n+[Q(1)])
        u=[Q(1)]*d
        seq=[Q(1)]
        for _ in range(2*order):
            seq.append(dot(pi[:-1],u))
            u=matvec(A,u)
        result["hankel_minor"]=_det([[seq[i+j] for j in range(order+1)] for i in range(order+1)])
    return result


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("build","audit"))
    p.add_argument("arg")
    a=p.parse_args()
    try:
        if a.mode=="build":
            P=build(int(a.arg))
            out=dict(P=P,labels=["A"]*(len(P)-1)+["B"],audit=audit(P))
        else:
            out=audit(json.loads(a.arg,parse_float=str))
        print(json.dumps(out,default=str))
    except (ValueError,ZeroDivisionError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
