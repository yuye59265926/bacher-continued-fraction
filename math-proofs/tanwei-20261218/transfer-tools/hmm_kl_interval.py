#!/usr/bin/env python3
"""Certified stationary HMM KL-rate interval, using rational arithmetic only.

JSON stdin keys: P, Q (objects mapping letters to rational matrices), history
(nonnegative integer, default 5), log_terms (positive integer, default 18).
For each letter its matrix is strictly positive on all rows of a fixed nonempty
subset of columns and zero elsewhere. The summed kernel must be stochastic,
and every state occurs in at least one positive column. Enumerates all histories;
use for small alphabets and short histories. Bounds are in nats per symbol.
"""
from fractions import Fraction as F
from itertools import product
import json
import sys

def solve(A,b):
    r=[list(map(F,x))+[F(y)] for x,y in zip(A,b)]
    for j in range(len(b)):
        i=next(i for i in range(j,len(b)) if r[i][j])
        r[i],r[j]=r[j],r[i]
        v=r[j][j]
        r[j]=[x/v for x in r[j]]
        for i in range(len(b)):
            if i!=j and r[i][j]:
                v=r[i][j]
                r[i]=[x-v*y for x,y in zip(r[i],r[j])]
    return [x[-1] for x in r]

class Model:
    def __init__(self,A):
        if not A:
            raise ValueError("a nonempty alphabet is required")
        self.a=list(A)
        self.P=P={a:[[F(z) for z in row] for row in A[a]] for a in self.a}
        self.n=n=len(P[self.a[0]])
        if not n or any(len(B)!=n or any(len(row)!=n for row in B) for B in P.values()):
            raise ValueError("letter kernels must share the same square state space")
        self.em={}; self.R={}; self.tau={}
        joint_columns=[]
        for a,B in P.items():
            pos=[]
            for col in zip(*B):
                if min(col)>0: 
                    pos.extend(col); joint_columns.append(col)
                elif any(col):
                    raise ValueError("a letter column must be all strictly positive or all zero")
            if not pos: raise ValueError("every letter must have a nonempty positive support")
            self.em[a]=list(map(sum,B))
            self.R[a]=F(1) if sum(min(col)>0 for col in zip(*B))==1 else max(pos)/min(pos)
            self.tau[a]=1-1/self.R[a]
        T=[[sum(P[a][i][j] for a in P) for j in range(n)] for i in range(n)]
        if any(sum(row)!=1 or min(row)<=0 for row in T):
            raise ValueError("the sum of letter matrices must be a positive stochastic matrix")
        systems=[[T[i][j]-(i==j) for i in range(n)] for j in range(n-1)] + [[1]*n]
        self.pi=solve(systems,[0]*(n-1)+[1])
        self.rho=1-sum(min(col) for col in joint_columns)

    def step(self,row,a):
        return [sum(x*y for x,y in zip(row,col) if x and y) for col in zip(*self.P[a])]

    def predict(self,row):
        s=sum(row)
        return {a:sum(x*y for x,y in zip(row,e) if x)/s for a,e in self.em.items()}

    def forget(self,w):
        if not w: return F(1)
        b=(self.R[w[0]]-1)/2
        for a in w[1:]: b*=self.tau[a]
        return min(b,F(1))

def log_fraction(x,n):
    if x<=0: raise ValueError("log input must be positive")
    y=F(x); k=0
    while y<1: y*=2; k-=1
    while y>=2: y/=2; k+=1
    def series(z):
        p=z; x=F(0)
        for j in range(n):
            x+=2*p/(2*j+1)
            p*=z*z
        return x, x+2*p/((2*n+1)*(1-z*z))
    lo,hi=series((y-1)/(y+1))
    if k:
        a,b=series(F(1,3))
        lo+=k*(a if k>=0 else b)
        hi+=k*(b if k>=0 else a)
    return lo,hi

def kl_bounds(p,q,n):
    l=u=F(0)
    for a,x in p.items():
        t,s=log_fraction(x/q[a],n)
        l+=x*t; u+=x*s
    return max(l,F(0)),u

def eq_words(P,Q):
    """Exact weighted-row span equality; no word-length enumeration."""
    from collections import deque
    n=P.n
    q=deque([P.pi+Q.pi])
    basis={}
    while q:
        z=q.popleft()
        for k,v in sorted(basis.items()):
            if z[k]: z=[x-z[k]*y for x,y in zip(z,v)]
        if not any(z): continue
        if sum(z[:n])!=sum(z[n:]): return False
        i=next(i for i,x in enumerate(z) if x)
        factor=z[i]
        basis[i]=[x/factor for x in z]
        for a in P.a: q.append(P.step(z[:n],a)+Q.step(z[n:],a))
    return True

def certificate(P,Q,history=5,log_terms=18):
    if type(history) is not int or history<0 or type(log_terms) is not int or log_terms<1:
        raise ValueError("history must be nonnegative and log_terms positive")
    P,Q=Model(P),Model(Q)
    if set(P.a)!=set(Q.a): raise ValueError("P and Q must use the same alphabet")
    if eq_words(P,Q):
        return {"exactly_equal":True,"KL_rate_lower":F(0),"KL_rate_upper":F(0)}
    floor={a:min(min(P.em[a]),min(Q.em[a])) for a in P.a}
    horizon=min(P.n+Q.n-1,history+1)
    TV=[F(0)]*(horizon+1)
    lo=hi=err=F(0)
    def visit(w,p,q):
        nonlocal lo,hi,err
        k=len(w)
        if k<=horizon:
            TV[k]+=abs(sum(p)-sum(q))/2
        if k==history:
            pp,qq=P.predict(p),Q.predict(q)
            l,u=kl_bounds(pp,qq,log_terms)
            mass=sum(p)
            lo+=mass*l; hi+=mass*u
            ep,eq=P.forget(w),Q.forget(w)
            eta=ep+eq
            bound=F(0)
            for a in P.a:
                d=abs(pp[a]-qq[a]); s=floor[a]
                bound+=(2*d+eta)*eta/(2*s)+d*d*max(ep,eq)/(2*s*s)
            err+=mass*bound
            if k<horizon:
                for a in P.a: TV[k+1]+=abs(sum(P.step(p,a))-sum(Q.step(q,a)))/2
        else:
            for a in P.a: visit(w+(a,),P.step(p,a),Q.step(q,a))
    visit((),P.pi,Q.pi)
    low=F(0)
    for h in range(1,horizon+1):
        L=1+Q.rho/(1-Q.rho**h)
        low=max(low,2*TV[h]**2/(h*L*L))
    return {"exactly_equal":False,
            "conditional_KL_lower":lo,"conditional_KL_upper":hi,
            "history_tail_error":err,"KL_rate_lower":max(lo-err,low),
            "KL_rate_upper":hi+err,
            "disjoint_word_lower":low,"tested_TV":TV[1:]}

def serial(x):
    if isinstance(x,F): return str(x)
    if isinstance(x,list): return [serial(v) for v in x]
    if isinstance(x,dict): return {k:serial(v) for k,v in x.items()}
    return x

def main():
    request=json.load(sys.stdin,parse_float=F)
    print(json.dumps(serial(certificate(**request)),indent=2))

if __name__=="__main__":
    main()
