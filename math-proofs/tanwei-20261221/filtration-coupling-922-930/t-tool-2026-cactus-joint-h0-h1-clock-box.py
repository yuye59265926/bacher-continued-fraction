"""Joint minimum H0 and H1 on a cactus with independent time boxes (A447).

Coordinates 0..n-1 are vertices; n+k is the gate on edges[k].
A gate is usable only if both its endpoints are present. One flag holds
a coordinate at its upper endpoint, rather than constraining it further.
It decides simultaneous unconditional minima or given cycle deadlines,
and computes the smallest possible largest premature-cycle loss.
"""
from fractions import Fraction as F
from heapq import heapify,heappop,heappush
from bisect import bisect_right
from itertools import combinations

class CactusClock:
    def __init__(self,n,edges):
        if n<1:raise ValueError("empty vertex set")
        self.n=n
        self.E=tuple(tuple(e) for e in edges)
        self.N=n+len(self.E)
        self.adj=[[] for _ in range(n)]
        pairs=set()
        for i,(u,v) in enumerate(self.E):
            if not(0<=u<n and 0<=v<n and u!=v):raise ValueError("bad edge")
            e=(min(u,v),max(u,v))
            if e in pairs:raise ValueError("parallel edges not supported")
            pairs.add(e)
            self.adj[u].append((v,i));self.adj[v].append((u,i))
        self.blocks=self._blocks()
        self.sequence=[]
        for block in self.blocks:
            local={}
            for i in block:
                u,v=self.E[i]
                local.setdefault(u,[]).append((v,i))
                local.setdefault(v,[]).append((u,i))
            v=min(local)
            if len(block)==1:
                w,i=local[v][0];seq=(v,n+i,w)
            else:
                if len(block)<3 or any(len(a)!=2 for a in local.values()):
                    raise ValueError("not a cactus")
                path=[];u=v;prev=-1
                while True:
                    w,i=next((w,i) for w,i in local[u] if i!=prev)
                    path.extend((u,n+i))
                    if w==v:break
                    u,prev=w,i
                seq=tuple(path)
            self.sequence.append(seq)
        self.sequence=tuple(self.sequence)

    def _blocks(self):
        n=self.n;idx=[-1]*n;lo=[0]*n;edge_stack=[];out=[];time=0
        for root in range(n):
            if idx[root]>=0:continue
            idx[root]=lo[root]=time;time+=1;stack=[(root,-1,0)]
            while stack:
                u,parent,i=stack.pop()
                if i<len(self.adj[u]):
                    stack.append((u,parent,i+1))
                    v,e=self.adj[u][i]
                    if e==parent:continue
                    if idx[v]<0:
                        edge_stack.append(e)
                        idx[v]=lo[v]=time;time+=1
                        stack.append((v,e,0))
                    elif idx[v]<idx[u]:
                        edge_stack.append(e);lo[u]=min(lo[u],idx[v])
                elif parent>=0:
                    v=stack[-1][0];lo[v]=min(lo[v],lo[u])
                    if lo[u]>=idx[v]:
                        B=[]
                        while True:
                            b=edge_stack.pop();B.append(b)
                            if b==parent:break
                        out.append(tuple(sorted(B)))
        return tuple(sorted(out))

    def _box(self,lower,upper):
        L,U=tuple(map(F,lower)),tuple(map(F,upper))
        if len(L)!=self.N or len(U)!=self.N or any(l>u for l,u in zip(L,U)):
            raise ValueError("bad endpoint box")
        return L,U

    def _flood(self,L,U,exclude=()):
        forbid=set(exclude);n=self.n
        d=list(U[:n]);H=[(a,i) for i,a in enumerate(d)];heapify(H)
        while H:
            a,x=heappop(H)
            if a!=d[x]:continue
            for y,e in self.adj[x]:
                if e in forbid:continue
                z=max(a,L[y],L[n+e])
                if z<d[y]:d[y]=z;heappush(H,(z,y))
        return tuple(d)+tuple(L[n:])

    def _thresholds(self,L,U,extra=()):
        times=sorted(set(L+U)|set(extra));n=self.n;out=[]
        for B,S in zip(self.blocks,self.sequence):
            levels=self._flood(L,U,B)
            ban={};pair={}
            cycle=len(B)>1
            for t in times: # first occurrence is the strongest bound
                R={s for s in S if s<n and levels[s]<=t}
                if len(R)<2:continue
                presence=[L[s]<=t for s in S]
                if cycle and all(presence):
                    for s in R:
                        if U[s]>t:ban.setdefault(s,t)
                    cuts=[i for i,s in enumerate(S) if s in R]
                    gap=[(s,(bisect_right(cuts,i)-1)%len(cuts))
                         for i,s in enumerate(S) if s not in R and U[s]>t]
                    for (x,j),(y,k) in combinations(gap,2):
                        if j!=k:pair.setdefault((min(x,y),max(x,y)),t)
                    continue
                if cycle:
                    i=presence.index(False); seq=S[i+1:]+S[:i+1]
                else:seq=S
                start=end=None
                def finish(start,end):
                    if start is not None and end is not None and start<end:
                        for s in seq[start:end+1]:
                            if U[s]>t:ban.setdefault(s,t)
                for j,s in enumerate(seq):
                    if L[s]>t:
                        finish(start,end);start=end=None
                    elif s in R:
                        if start is None:start=j
                        end=j
                finish(start,end)
            out.append((ban,pair))
        return tuple(out)

    def upper_births(self,upper):
        U=tuple(map(F,upper))
        if len(U)!=self.N:raise ValueError("wrong vector length")
        return {i:max(U[s] for s in S) for i,S in enumerate(self.sequence)
                if len(self.blocks[i])>1}

    def constraints(self,lower,upper):
        """Binary full-upper-endpoint audit for each block."""
        L,U=self._box(lower,upper);out=[]
        for i,(ban,pair) in enumerate(self._thresholds(L,U)):
            S=self.sequence[i];need=None
            if len(self.blocks[i])>1:
                height=max(U[s] for s in S)
                if not any(L[s]==height for s in S):
                    need=frozenset(s for s in S if U[s]==height)
            out.append((frozenset(ban),frozenset(pair),need))
        return tuple(out)

    def both(self,lower,upper):
        L,U=self._box(lower,upper)
        return self.delay(L,U,self.upper_births(U))

    def delay(self,lower,upper,deadlines):
        """Keep minimum H0 and delay each indexed cycle until its deadline.
        Deadlines are lower bounds on births, not exact required births.
        Keys use index in blocks/sequence, and must be simple cycle blocks.
        """
        L,U=self._box(lower,upper);n=self.n
        ub=self.upper_births(U)
        deadlines={i:F(t) for i,t in deadlines.items()}
        if not set(deadlines)<=set(ub):raise ValueError("index not a cycle block")
        if any(d>ub[i] for i,d in deadlines.items()):return None
        C=self._thresholds(L,U,deadlines.values());b=len(C)
        values=[{a} for a in L]
        for i,d in deadlines.items():
            for s in self.sequence[i]:
                if L[s]<d<=U[s]:values[s].add(d)
        values=[tuple(sorted(a)) for a in values]

        adj=[[] for _ in range(n+b)]
        for j,S in enumerate(self.sequence,n):
            for v in S:
                if v<n:adj[v].append(j);adj[j].append(v)
        order=[];parent=[None]*(n+b);roots=[]
        for v in range(n):
            if parent[v] is not None:continue
            roots.append(v);parent[v]=-1;q=[v]
            for a in q:
                order.append(a)
                for y in adj[a]:
                    if y==parent[a]:continue
                    if parent[y] is not None:raise AssertionError("block graph not a forest")
                    parent[y]=a;q.append(y)
        D=[None]*(n+b)
        for a in reversed(order):
            children=[v for v in adj[a] if v!=parent[a]]
            if a<n:
                D[a]={h for h in values[a] if all(h in D[y] for y in children)}
                continue
            ban,conf=C[a-n];S=self.sequence[a-n];need=deadlines.get(a-n)
            def solve(h):
                dom={s:([i for i in values[s] if i in D[s]] if s<n else list(values[s]))
                     for s in S if s!=parent[a]}
                dom[parent[a]]=[h]
                for s,t in ban.items():dom[s]=[i for i in dom[s] if i<=t]
                if any(not a for a in dom.values()):return None
                f={s:a[0] for s,a in dom.items()}
                if any(f[s]>t and f[v]>t for (s,v),t in conf.items()):return None
                if need is None or max(f.values())>=need:return f
                for s in sorted(S):
                    h0=next((i for i in dom[s] if i>=need),None)
                    if h0 is not None and all((f[v] if v!=s else h0)<=t or
                       (f[w] if w!=s else h0)<=t for (v,w),t in conf.items()):
                        f[s]=h0;return f
                return None
            D[a]={h:Y for h in values[parent[a]] if (Y:=solve(h)) is not None}
        if any(not D[r] for r in roots):return None
        holds=list(L);state={r:min(D[r]) for r in roots}
        for a in order:
            h=state[a]
            if a<n:
                holds[a]=h
                for y in adj[a]:
                    if y!=parent[a]:state[y]=h
            else:
                chosen=D[a][h]
                for v,t in chosen.items():
                    if v>=n:holds[v]=t
                    elif v!=parent[a]:state[v]=t
        clocks=self._flood(holds,U)
        return dict(clocks=clocks,holds=tuple(holds),
                    held=tuple(i for i,v in enumerate(holds) if v>L[i]),
                    births=self.upper_births(clocks))

    def min_early(self,lower,upper):
        """Exact minimum max_C(upper_birth_C - realized_birth_C)
        subject to the unconditionally minimal H0. No cycles -> zero.
        """
        L,U=self._box(lower,upper)
        top=self.upper_births(U);bot=self.upper_births(L)
        high=max((d-bot[i] for i,d in top.items()),default=F(0))
        candidates={F(0),high};events=set(L+U)
        for d in top.values():
            candidates.update(d-t for t in events if 0<=d-t<=high)
        T=sorted(candidates);a=-1;b=len(T)-1
        def check(j):
            return self.delay(L,U,{i:d-T[j] for i,d in top.items()})
        while b-a>1:
            j=(a+b)//2
            if check(j) is None:a=j
            else:b=j
        R=check(b)
        assert R is not None
        return T[b],R,len(T)
