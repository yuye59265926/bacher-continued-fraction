"""A264: exact landmark compression for a finite TP2 Monge target menu.

Requires original A263 file t-tool-2026-fixed-monge-menu-loss.py in the same
folder (or a preloaded module fixed_monge_menu_loss). Fractions, Python stdlib.
All indices refer to the original input order. Guard rejects outside TP2.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import importlib.util
import sys

NAME="fixed_monge_menu_loss"
if NAME not in sys.modules:
    filename=Path(__file__).with_name("t-tool-2026-fixed-monge-menu-loss.py")
    spec=importlib.util.spec_from_file_location(NAME,filename)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from fixed_monge_menu_loss import exact_worst_loss


def _matrix(cost):
    c=tuple(tuple(map(F,row)) for row in cost)
    if not c or not c[0] or any(len(row)!=len(c[0]) for row in c):
        raise ValueError("nonempty rectangular cost matrix required")
    return c


def _ord(allowed,n):
    a=tuple(range(n)) if allowed is None else tuple(sorted(set(allowed)))
    if not a or any(not isinstance(j,int) or not 0<=j<n for j in a):
        raise ValueError("invalid target menu")
    return a


def _tp(c,Y):
    d=tuple(tuple(c[i+1][j]+c[i][k]-c[i][j]-c[i+1][k]
                 for j,k in zip(Y,Y[1:])) for i in range(len(c)-1))
    if any(v<0 for row in d for v in row):
        return False
    for i in range(len(d)):
        for k in range(i+1,len(d)):
            old=None
            for a,b in zip(d[i],d[k]):
                if a+b:
                    if old is not None and old[0]*b<a*old[1]:
                        return False
                    old=(a,b)
    return True


def tp2_monge(cost,allowed=None):
    c=_matrix(cost)
    return _tp(c,_ord(allowed,len(c[0])))


@dataclass(frozen=True)
class Menu:
    retained: tuple
    loss: F
    witness: object = None


class MenuDesigner:
    def __init__(self,cost,allowed=None):
        self.c=_matrix(cost)
        self.ys=_ord(allowed,len(self.c[0]))
        if not _tp(self.c,self.ys):
            raise ValueError("requires Monge and nonnegative ordered minors of mixed increments")
        self.rank={j:i for i,j in enumerate(self.ys)}
        self._cached=lru_cache(None)(self._uncached)

    def _uncached(self,i,j):
        return exact_worst_loss(self.c,self.ys[i:j+1])

    def _certificate(self,idx):
        if len(idx)<=1:
            return Menu(tuple(self.ys[i] for i in idx),F(0))
        w=max((self._cached(a,b) for a,b in zip(idx,idx[1:])),key=lambda z:z.gap)
        return Menu(tuple(self.ys[i] for i in idx),w.gap,w if w.gap else None)

    def certify(self,retained):
        """Report the actual maximal source-pair loss and attaining witness."""
        ids=tuple(sorted(set(retained)))
        if (not ids or ids[0]!=self.ys[0] or ids[-1]!=self.ys[-1]
                or any(i not in self.rank for i in ids)):
            raise ValueError("retain both extremes and use only allowed positions")
        return self._certificate(tuple(self.rank[i] for i in ids))

    def greedy(self,tolerance):
        """Using farthest feasible cuts gives the minimum landmark count."""
        eps=F(tolerance)
        if eps<0:
            raise ValueError("tolerance must be nonnegative")
        a=0
        cut=[0]
        n=len(self.ys)
        while a<n-1:
            lo,hi=a+1,n
            # Consecutive allowed sites have zero internal loss.
            while hi-lo>1:
                j=(lo+hi)//2
                if self._cached(a,j).gap<=eps:
                    lo=j
                else:
                    hi=j
            cut.append(lo)
            a=lo
        return self._certificate(cut)

    def exact_count(self,landmarks):
        """Exactly k retained points including endpoints, via bottleneck DP."""
        n=len(self.ys)
        if (not isinstance(landmarks,int) or not 1<=landmarks<=n
                or (n>1 and landmarks<2)):
            raise ValueError("invalid landmark count")
        if n==1:
            return self._certificate((0,))
        parent=[]
        old=[F(0)]+[None]*(n-1)
        for step in range(1,landmarks):
            new=[None]*n
            pars=[None]*n
            for b in range(step,n):
                for a in range(step-1,b):
                    if old[a] is None:
                        continue
                    value=max(old[a],self._cached(a,b).gap)
                    if new[b] is None or value<new[b]:
                        new[b]=value
                        pars[b]=a
            parent.append(pars)
            old=new
        cut=[n-1]
        for pars in reversed(parent):
            cut.append(pars[cut[-1]])
        out=self._certificate(tuple(reversed(cut)))
        assert out.loss==old[-1]
        return out
