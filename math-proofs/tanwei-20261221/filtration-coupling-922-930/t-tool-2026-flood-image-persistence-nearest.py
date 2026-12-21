"""Exact minimal H0 persistence and closest realization in a time box.

Coordinates are first n vertex release times, then one gate per edge in
the constructor's order. Edge (u,v) appears at max(time[u],time[v],gate).
All rational values are Fraction-compatible; no dependencies.
"""
from fractions import Fraction as F
from collections import defaultdict
from heapq import heapify, heappush, heappop
from itertools import combinations

class FloodGraph:
    def __init__(self,n,edges):
        if n<1:raise ValueError("require at least one vertex")
        self.n=n
        self.E=tuple(tuple(e) for e in edges);m=len(self.E)
        self.N=n+m;adj=[[] for _ in range(n)]
        simple=set()
        for k,(u,v) in enumerate(self.E,n):
            if not(0<=u<n and 0<=v<n and u!=v):raise ValueError("invalid edge")
            e=(min(u,v),max(u,v))
            if e in simple:raise ValueError("duplicate edge")
            simple.add(e)
            adj[u].append((v,k));adj[v].append((u,k))
        self.adj=adj

    def values(self,x):
        x=tuple(map(F,x))
        if len(x)!=self.N:raise ValueError("wrong number of vertex/edge coordinates")
        return x

    def box(self,lower,upper):
        L,U=self.values(lower),self.values(upper)
        if any(l>u for l,u in zip(L,U)):raise ValueError("empty box")
        return L,U

    def flood(self,lower,upper):
        """Realize the image of H0(upper)->H0(lower), with earliest gates."""
        L,U=self.box(lower,upper);n=self.n
        q=list(U[:n]); heap=[(d,u) for u,d in enumerate(q)];heapify(heap)
        while heap:
            d,u=heappop(heap)
            if d!=q[u]:continue
            for v,k in self.adj[u]:
                r=max(d,L[v],L[k])
                if r<q[v]:q[v]=r;heappush(heap,(r,v))
        return tuple(q)+L[n:]

    def barcode(self,x):
        """Ordinary H0, half-open [birth,death); None denotes infinity."""
        x=self.values(x);n=self.n
        parent=list(range(n));size=[1]*n;birth=list(x[:n]);bars=[]
        def find(i):
            while parent[i]!=i:
                parent[i]=parent[parent[i]]
                i=parent[i]
            return i
        for d,u,v in sorted((max(x[i],x[j],x[k]),i,j) for k,(i,j) in enumerate(self.E,n)):
            u,v=find(u),find(v)
            if u==v:continue
            a,b=sorted((birth[u],birth[v]))
            if b<d:bars.append((b,d))
            if size[u]<size[v]:u,v=v,u
            parent[v]=u;size[u]+=size[v];birth[u]=a
        bars.extend((birth[u],None) for u in range(n) if find(u)==u)
        return tuple(sorted(bars,key=lambda ab:(ab[0],ab[1] is None,ab[1] or F(0))))

    def beta_events(self,x):
        """Canonical step function encoded by nonzero changes."""
        D=defaultdict(int)
        for b,d in self.barcode(x):
            D[b]+=1
            if d is not None:D[d]-=1
        return tuple(sorted((h,z) for h,z in D.items() if z))

    def nearest_minimal(self,lower,upper,target,weights=None):
        """Exact min max_k |x_k-target_k|/w_k with minimal box barcode.
        Return optimum eps, a realizing vector and number of candidate eps.
        Weights strictly positive. This is not arbitrary barcode fitting.
        """
        L,U=self.box(lower,upper)
        y=self.values(target)
        w=self.values(weights) if weights is not None else (F(1),)*self.N
        if min(w)<=0:raise ValueError("weights must be positive")
        want=self.beta_events(self.flood(L,U))
        upper_eps=max(max(abs(y[i]-L[i]),abs(y[i]-U[i]))/w[i]
                      for i in range(self.N))
        forms={(a,F(0)) for a in L+U}|{(a,s*b) for a,b in zip(y,w) for s in (1,-1)}
        cuts={F(0),upper_eps}
        for (a,b),(c,d) in combinations(forms,2):
            if b!=d:
                x=(c-a)/(b-d)
                if 0<=x<=upper_eps:cuts.add(x)
        T=sorted(cuts)
        def oracle(r):
            Lp=tuple(max(a,b-r*c) for a,b,c in zip(L,y,w))
            Up=tuple(min(a,b+r*c) for a,b,c in zip(U,y,w))
            if any(a>b for a,b in zip(Lp,Up)):return None
            xp=self.flood(Lp,Up)
            return xp if self.beta_events(xp)==want else None
        lo=-1;hi=len(T)-1
        while hi-lo>1:
            j=(lo+hi)//2
            if oracle(T[j]) is None:lo=j
            else:hi=j
        answer=oracle(T[hi])
        assert answer is not None
        return T[hi],answer,len(T)
