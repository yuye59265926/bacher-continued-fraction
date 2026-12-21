"""A335: exact cut certificates for tolerance/violation profiles centered at
a known finite strict ultrametric. No arbitrary inconsistent-center fitting.
Standard library, rational distances and nonnegative rational costs.
"""
from collections import deque
from dataclasses import dataclass
from fractions import Fraction as F


def Q(x):
    if not isinstance(x,(int,F)):
        raise TypeError("use int/Fraction, not floating point")
    return F(x)


def key(i,j):
    return (min(i,j),max(i,j))


def _add(arcs,i,j,c):
    arcs[i,j]=arcs.get((i,j),F(0))+c


def _undir(arcs,i,j,c):
    _add(arcs,i,j,c)
    _add(arcs,j,i,c)


@dataclass(frozen=True)
class FlowCert:
    value:F
    side:tuple
    arcs:tuple
    net_flow:tuple


def mincut(n,arcs,s,t):
    """Edmonds--Karp; returns a cut and an antisymmetric feasible-flow ledger."""
    if s==t:
        raise ValueError("distinct terminals required")
    res=[[F(0) for _ in range(n)] for _ in range(n)]
    adj=[set() for _ in range(n)]
    for (i,j),c in arcs.items():
        if c<0 or i==j:
            raise ValueError("invalid directed capacity")
        if c:
            res[i][j]+=c
            adj[i].add(j); adj[j].add(i)
    adj=list(map(sorted,adj))
    value=F(0)
    while True:
        prev={s:s}
        todo=deque([s])
        while todo and t not in prev:
            i=todo.popleft()
            for j in adj[i]:
                if j not in prev and res[i][j]>0:
                    prev[j]=i
                    todo.append(j)
        if t not in prev:
            nodes=tuple(sorted(prev))
            break
        p=t; path=[]
        while p!=s:
            q=prev[p]; path.append((q,p));p=q
        v=min(res[i][j] for i,j in path)
        for i,j in path:
            res[i][j]-=v
            res[j][i]+=v
        value+=v
    flow=tuple((i,j,arcs.get((i,j),F(0))-res[i][j])
               for i in range(n) for j in adj[i] if i<j)
    return FlowCert(value,nodes,tuple((i,j,c) for (i,j),c in sorted(arcs.items()) if c),flow)


def closure(U):
    n=len(U)
    d=[list(v) for v in U]
    for k in range(n):
        for i in range(n):
            for j in range(i+1,n):
                d[i][j]=d[j][i]=min(d[i][j],max(d[i][k],d[k][j]))
    return tuple(map(tuple,d))


@dataclass(frozen=True)
class Cut:
    mode:str
    pair:tuple
    threshold:F
    cost:F
    removed:tuple
    side_a:tuple
    side_b:tuple
    dual:FlowCert


class Verifier:
    def __init__(self,u,tau,weights=None):
        self.u=tuple(tuple(map(Q,row)) for row in u)
        self.n=n=len(self.u)
        self.tau=Q(tau)
        if n<2 or self.tau<0 or any(len(v)!=n for v in self.u):
            raise ValueError("need square strict ultrametric and tau>=0")
        for i in range(n):
            if self.u[i][i]!=0:
                raise ValueError("nonzero diagonal")
            for j in range(i+1,n):
                if self.u[i][j]!=self.u[j][i] or self.u[i][j]<=0:
                    raise ValueError("not symmetric strict positive off diagonal")
                if any(self.u[i][j]>max(self.u[i][k],self.u[k][j]) for k in range(n)):
                    raise ValueError("center must itself be ultrametric")
        if weights is None:
            weights={(i,j):1 for i in range(n) for j in range(i+1,n)}
        self.w={}
        for (i,j),v in weights.items():
            v=Q(v)
            if not 0<=i<j<n or v<0:
                raise ValueError("use ordered unordered-pair keys i<j and nonnegative weights")
            if v:
                self.w[i,j]=v

    def _pair(self,i,j):
        i,j=key(i,j)
        if not 0<=i<j<self.n:
            raise ValueError("distinct valid endpoints required")
        return i,j

    def raise_cut(self,i,j,z):
        """Minimum violation cost to force distance strictly above z>=0."""
        i,j=self._pair(i,j);z=Q(z)
        if z<0:
            raise ValueError("negative threshold")
        arcs={}
        E=[]
        for (a,b),c in self.w.items():
            if self.u[a][b]+self.tau<=z:
                E.append((a,b));_undir(arcs,a,b,c)
        C=mincut(self.n,arcs,i,j)
        S=set(C.side)
        rem=tuple(e for e in sorted(E) if (e[0] in S)!=(e[1] in S))
        return Cut("raise",(i,j),z,C.value,rem,tuple(sorted(S)),
                   tuple(a for a in range(self.n) if a not in S),C)

    def down_cut(self,i,j):
        """None when h-tau<=0. Otherwise common cost for every 0<t<h-tau."""
        i,j=self._pair(i,j);h=self.u[i][j]
        if h<=self.tau:
            return None
        F0=[(a,b) for a,b in self.w if self.u[a][b]<h-2*self.tau]
        adj=[[] for _ in range(self.n)]
        for a,b in F0:
            adj[a].append(b);adj[b].append(a)
        def comp(z):
            S={z};todo=[z]
            while todo:
                a=todo.pop()
                for b in adj[a]:
                    if b not in S:
                        S.add(b);todo.append(b)
            return S
        A,B=comp(i),comp(j)
        if A&B:
            raise AssertionError("ultrametric threshold invariant broken")
        arcs={}
        within=[]
        for a,b in F0:
            if a in A or a in B:
                within.append((a,b))
                _undir(arcs,a,b,self.w[a,b])
        across=[]
        for a in A:
            for b in B:
                c=self.w.get(key(a,b),F(0))
                if c:
                    assert self.u[a][b]==h
                    across.append((a,b))
                    _add(arcs,a,b,c)
        C=mincut(self.n,arcs,i,j)
        X=set(C.side)
        S,T=A&X,B-X
        rem=[(a,b) for a,b in within if (a in X)!=(b in X)]
        rem += [key(a,b) for a,b in across if a in S and b in T]
        return Cut("down",(i,j),h-self.tau,C.value,tuple(sorted(rem)),
                   tuple(sorted(S)),tuple(sorted(T)),C)

    def violation_cost(self,v):
        return sum((c for (a,b),c in self.w.items()
                    if abs(v[a][b]-self.u[a][b])>self.tau),F(0))

    def witness(self,cut,t=None):
        """Witness for the supplied cut computed on this Verifier."""
        i,j=cut.pair
        if cut.mode=="down":
            t=cut.threshold/2 if t is None else Q(t)
            if not 0<t<cut.threshold:
                raise ValueError("want strictly positive target below h-tau")
        elif cut.mode!="raise" or t is not None:
            raise ValueError("bad cut mode or redundant threshold")
        lim=max(max(map(max,self.u))+self.tau,cut.threshold)+1
        U=[[lim for _ in range(self.n)] for _ in range(self.n)]
        erased=set(cut.removed)
        for a in range(self.n):
            U[a][a]=F(0)
        for a,b in self.w:
            if (a,b) not in erased:
                U[a][b]=U[b][a]=self.u[a][b]+self.tau
        if cut.mode=="down":
            U[i][j]=U[j][i]=t
        m=closure(U)
        if cut.mode=="raise":
            assert m[i][j]>cut.threshold
        else:
            assert m[i][j]<=t
        assert self.violation_cost(m)==cut.cost
        return m

    def ranges(self,i,j,budget):
        """Coordinate infimum/supremum under a violation budget; None=+infty.
        Zero lower endpoint can be nonattained for strict ultrametrics.
        """
        i,j=self._pair(i,j);budget=Q(budget)
        if budget<0:
            raise ValueError("budget must be nonnegative")
        lo=max(F(0),self.u[i][j]-self.tau)
        c=self.down_cut(i,j)
        if c is not None and c.cost<=budget:
            lo=F(0)
        levels=sorted({self.u[a][b]+self.tau for a,b in self.w})
        l,r=0,len(levels)
        while l<r:
            m=(l+r)//2
            if self.raise_cut(i,j,levels[m]).cost>budget:
                r=m
            else:
                l=m+1
        return lo,levels[l] if l<len(levels) else None

    def global_margin(self,Delta=None):
        """Least violation cost for sup separation strictly above Delta>=tau.
        Returns a cut; global_witness forces the requested separation.
        """
        Delta=self.tau if Delta is None else Q(Delta)
        if Delta<self.tau:
            raise ValueError("use Delta>=tau")
        best=None
        for i in range(self.n):
            for j in range(i+1,self.n):
                candidates=[self.raise_cut(i,j,self.u[i][j]+Delta)]
                if self.u[i][j]>Delta:
                    candidates.append(self.down_cut(i,j))
                for c in candidates:
                    if best is None or c.cost<best.cost:
                        best=c
        return best

    def global_witness(self,Delta=None):
        Delta=self.tau if Delta is None else Q(Delta)
        c=self.global_margin(Delta)
        i,j=c.pair
        t=(self.u[i][j]-Delta)/2 if c.mode=="down" else None
        return c,self.witness(c,t)


if __name__=="__main__":
    u=((0,2,3,3),(2,0,3,3),(3,3,0,2),(3,3,2,0))
    V=Verifier(u,1,{(0,1):4,(2,3):4,(0,2):1,(0,3):1,(1,2):1,(1,3):1})
    c=V.global_margin()
    print(c.mode,c.pair,c.cost,c.removed,V.witness(c))
