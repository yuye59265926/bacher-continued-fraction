#!/usr/bin/env python3
"""Exact residual-sign cell certificates for positive-weight scalar regression.
JSON: A,b, optional C,d for Cx<=d, point; optional support and even powers.
b includes row-wise loss centers. Output KKT witnesses for all selected
powers (and a universal sign witness), or a feasible tangent obstruction.
Set mode="catalogue_1d" to enumerate every 1D point/interval sign cell.
"""
from fractions import Fraction as F
from itertools import combinations
import json
import sys


def frac(x):
    if isinstance(x,(bool,float)):
        raise ValueError("use exact integers or rational strings")
    return F(x)


def v(a):return tuple(map(frac,a))
def fmt(a):return list(map(str,a))
def dot(a,b):return sum((x*y for x,y in zip(a,b)),F(0))
def sgn(a):return 1 if a>0 else -1 if a<0 else 0


def solve(A,b):
    M=[list(a)+[z] for a,z in zip(A,b)]
    n=len(A)
    for i in range(n):
        j=next((j for j in range(i,n) if M[j][i]),None)
        if j is None:return None
        M[i],M[j]=M[j],M[i]
        z=M[i][i];M[i]=[x/z for x in M[i]]
        for j in range(n):
            if i!=j and M[j][i]:
                z=M[j][i];M[j]=[u-z*w for u,w in zip(M[j],M[i])]
    return tuple(r[-1] for r in M)


def cone_projection(columns,b):
    """Projection onto a finitely generated cone via independent supports."""
    n=len(b)
    opt=None
    for k in range(min(len(columns),n)+1):
        for J in combinations(range(len(columns)),k):
            P=[columns[i] for i in J]
            z=solve([[dot(a,c) for c in P] for a in P],[dot(a,b) for a in P])
            if z is None or any(t<0 for t in z):
                continue
            u=tuple(sum((t*c[j] for t,c in zip(z,P)),F(0)) for j in range(n))
            r=tuple(x-y for x,y in zip(b,u))
            f=dot(r,r)
            if opt is None or f<opt[0]:
                out=[F(0)]*len(columns)
                for i,t in zip(J,z):
                    out[i]=t
                opt=(f,out,r)
            if f==0:
                return out,r
    f,out,r=opt
    assert all(dot(r,a)<=0 for a in columns)
    assert dot(r,b)==f>0
    return out,r


class Spec:
    def __init__(self,D):
        self.A=[v(a) for a in D["A"]];self.b=v(D["b"])
        self.C=[v(a) for a in D.get("C",[])];self.d=v(D.get("d",[]))
        if not self.A or not self.A[0] or len(self.A)!=len(self.b) or len(self.C)!=len(self.d):
            raise ValueError("invalid design or inequalities")
        self.n=len(self.A[0])
        if any(len(r)!=self.n for r in self.A+self.C):
            raise ValueError("inconsistent vector dimensions")
        self.S=tuple(sorted(D.get("support",range(len(self.A)))))
        if len(set(self.S))!=len(self.S) or any(not 0<=i<len(self.A) for i in self.S):
            raise ValueError("invalid support")
        U=[self.A[i] for i in self.S]
        G=[[sum((a[i]*a[j] for a in U),F(0)) for j in range(self.n)] for i in range(self.n)]
        if solve(G,[F(0)]*self.n) is None:
            raise ValueError("selected observation rows must span")
        self.powers=tuple(D.get("powers",[2,4]))
        if any(not isinstance(p,int) or p<2 or p%2 for p in self.powers):
            raise ValueError("request positive even loss powers")

    def query(self,x):
        x=v(x)
        if len(x)!=self.n:raise ValueError("wrong point dimension")
        r=tuple(dot(a,x)-b for a,b in zip(self.A,self.b))
        d=tuple(dot(a,x)-b for a,b in zip(self.C,self.d))
        if any(z>0 for z in d):
            return {"feasible":False,"violated_constraint":next(i for i,z in enumerate(d) if z>0)}
        signature={"active":[i for i,z in enumerate(d) if not z],
                   "residual_signs":[sgn(z) for z in r]}
        J=signature["active"]
        I=[i for i in self.S if r[i]]
        Q=[tuple(sgn(r[i])*z for z in self.A[i]) for i in I]
        b=tuple(-sum((a[k] for a in Q),F(0)) for k in range(self.n))
        alpha,res=cone_projection(Q+[self.C[j] for j in J],b)
        if any(res):
            assert all(dot(a,res)<=0 for a in Q) and any(dot(a,res)<0 for a in Q)
            return {"feasible":False,"cell":signature,"tangent_descent":fmt(res)}
        gamma={i:1+t for i,t in zip(I,alpha)}
        mu=alpha[len(I):]
        weights={str(p):[str(gamma[i]/abs(r[i])**(p-1) if i in gamma else
                             F(1) if i in self.S else F(0)) for i in range(len(r))]
                 for p in self.powers}
        return {"feasible":True,"cell":signature,
                "signed_loads":{str(i):str(k) for i,k in gamma.items()},
                "normal_loads":{str(j):str(u) for j,u in zip(J,mu)},
                "weights_by_power":weights}

    def catalogue(self):
        if self.n!=1:
            raise ValueError("catalogue mode is one-dimensional")
        T=sorted({b/a[0] for a,b in zip(self.A+self.C,self.b+self.d) if a[0]})
        slots=[]
        for j in range(len(T)+1):
            l=T[j-1] if j else None
            h=T[j] if j<len(T) else None
            x=(l+h)/2 if l is not None and h is not None else h-1 if h is not None else l+1
            slots.append({"open_interval":[None if l is None else str(l),None if h is None else str(h)],
                          "test_point":str(x),"feasible":self.query((x,))["feasible"]})
            if j<len(T):
                slots.append({"point":str(h),"feasible":self.query((h,))["feasible"]})
        return {"cells":slots}


def analyze(D):
    S=Spec(D)
    return S.catalogue() if D.get("mode")=="catalogue_1d" else S.query(D["point"])


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"A":[[1],[1]],"b":[-1,1],"C":[[-1],[1]],"d":[0,2],
                          "mode":"catalogue_1d"}))
    else:
        print(json.dumps(analyze(json.load(sys.stdin)),indent=2))
