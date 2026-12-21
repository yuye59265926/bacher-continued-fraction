"""A271: optimal linear potential modes for an arbitrary-exterior port guarantee.

Finite undirected positive networks, rational data. Depends on A269.
An arbitrary prescribed basis has an exact pendant pencil and passivity test.
Budget thresholds for the optimal (possibly non-passive) linear model are
certified by rational inertia; no numerical eigenvalue test is used.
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
from short_spectral_certificate import inertia,response,_edges,_lap,_solve


@dataclass(frozen=True)
class Candidate:
    exact: tuple
    reduced: tuple
    passive: bool
    wrong_signs: tuple

    def count_above(self,factor):
        a=F(factor)
        return inertia([[a*x-y for x,y in zip(q,r)] for q,r in zip(self.exact,self.reduced)])[2]


class ModalPort:
    def __init__(self,n,internal,leak):
        if not isinstance(n,int) or n<1:
            raise ValueError("positive number of interior vertices required")
        E=_edges(n,internal)
        d=tuple(map(F,leak))
        if len(d)!=n or min(d)<0 or not any(d):
            raise ValueError("invalid ports")
        A=_lap(n,E)
        self.A=tuple(map(tuple,A))
        self.d=d
        self.ports=tuple(i for i,s in enumerate(d) if s)
        self.trace=response(n,E,self.ports)
        self.components=inertia(self.trace)[1]
        self.positive=len(self.ports)-self.components
        self.K=tuple(tuple(A[i][j]+(d[i] if i==j else 0) for j in range(n)) for i in range(n))
        Fp=[[d[v] if i==v else F(0) for v in self.ports] for i in range(n)]
        X=_solve(self.K,Fp)
        self.exact=tuple(tuple((d[u] if u==v else F(0))-d[u]*X[u][j]
                         for j,v in enumerate(self.ports)) for u in self.ports)

    def modes_needed(self,factor):
        """Min free modes BEYOND component constants for a desired factor."""
        f=F(factor)
        if f<1:
            raise ValueError("factor must be at least one")
        if f==1:
            return self.positive
        tau=1/(f-1)
        q=[[x-(tau*self.d[u] if i==j else 0) for j,x in enumerate(row)]
           for i,(u,row) in enumerate(zip(self.ports,self.trace))]
        return inertia(q)[2]-self.components

    def optimal_bracket(self,free_modes,rounds=35):
        r=free_modes
        if not isinstance(r,int) or r<0 or not isinstance(rounds,int) or rounds<0:
            raise ValueError("invalid mode budget or bisection length")
        if r>=self.positive:
            return F(1),F(1)
        lo,hi=F(1),F(2)
        while self.modes_needed(hi)>r:
            hi*=2
        for _ in range(rounds):
            m=(lo+hi)/2
            if self.modes_needed(m)>r:
                lo=m
            else:
                hi=m
        return lo,hi

    def lift(self,vectors):
        """Exactly harmonic extension of port vectors inside H (not through ports)."""
        V=tuple(tuple(map(F,x)) for x in vectors)
        if any(len(x)!=len(self.ports) for x in V):
            raise ValueError("wrong port dimension")
        I=[i for i in range(len(self.d)) if not self.d[i]]
        A0=[[self.A[i][j] for j in I] for i in I]
        F0=[[-sum(self.A[i][u]*x[j] for j,u in enumerate(self.ports)) for x in V] for i in I]
        X=_solve(A0,F0)
        out=[]
        for r,x in enumerate(V):
            v=[F(0)]*len(self.d)
            for u,a in zip(self.ports,x):
                v[u]=a
            for u,row in zip(I,X):
                v[u]=row[r]
            out.append(tuple(v))
        return tuple(out)

    def restricted(self,vectors):
        """Certify a supplied rational linearly independent internal basis."""
        B=tuple(tuple(map(F,v)) for v in vectors)
        n=len(self.d)
        if not B or any(len(v)!=n for v in B):
            raise ValueError("invalid internal basis")
        KB=tuple(tuple(sum(a*x for a,x in zip(row,w)) for row in self.K) for w in B)
        C=[[sum(x*y for x,y in zip(v,w)) for w in KB] for v in B]
        V=[[v[u]*self.d[u] for u in self.ports] for v in B]
        X=_solve(C,V)
        S=tuple(tuple((self.d[u] if i==j else F(0))-
                    sum(V[k][i]*X[k][j] for k in range(len(B)))
                 for j in range(len(self.ports))) for i,u in enumerate(self.ports))
        if inertia(S)!=(self.positive,self.components,0):
            raise ValueError("basis must contain each component-constant vector")
        bad=tuple((u,v) for i,u in enumerate(self.ports) for j,v in enumerate(self.ports)
                  if i<j and S[i][j]>0)
        return Candidate(self.exact,S,not bad,bad)


@dataclass(frozen=True)
class ThreePath:
    modal_factor: F
    passive_factor: F
    hard_two_group_factor: F
    minimum_b_sq: F


def equal_three_path(edge):
    """Both edges a>0, three unit port leaves, one free nonconstant mode.

    If retained vector is (1+b,-2b,-1+b), minimum_b_sq is the smallest
    passive b^2 after endpoint reflection. Formula is exact for real bases.
    """
    a=F(edge)
    if a<=0:
        raise ValueError("positive path conductance required")
    x=max(F(0),(1-2*a)/(9+18*a))
    return ThreePath(1+1/(3*a),
        1+((1+3*a)*3*x+(1+a)/3)/(a*(1+a+(1+3*a)*3*x)),
        1+(1+2*a)/(a*(2+3*a)),x)
