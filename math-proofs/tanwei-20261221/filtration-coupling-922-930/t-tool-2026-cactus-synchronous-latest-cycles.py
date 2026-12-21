"""A448: joint latest births of all cactus cycles subject to minimum H0.

Arguments are independent time boxes for n vertex times followed by the
edge-gate times in the constructor's edge order. A gate is usable only if
both endpoints also exist. Standard library exact rational arithmetic.
No pair exclusions or factor-state search are used.
"""
from fractions import Fraction as F
from heapq import heapify,heappop,heappush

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

    def coordinate_caps(self,lower,upper):
        """Exact largest admissible hold of each coordinate individually;
        also return original block-external port arrival times."""
        L,U=self._box(lower,upper);n=self.n
        caps=list(U);seen=[]
        for B,S in zip(self.blocks,self.sequence):
            reach=self._flood(L,U,B)
            seen.append({s:reach[s] for s in S if s<n})
            # Only port readiness and current-block activation are relevant.
            events=sorted(set(seen[-1].values())|{L[s] for s in S})
            for t in events:
                ports={s for s in S if s<n and reach[s]<=t}
                if len(ports)<2:continue
                if len(B)>1:
                    br=next((j for j,s in enumerate(S) if L[s]>t),None)
                    if br is None:
                        for s in ports:caps[s]=min(caps[s],t)
                        continue
                    seq=S[br+1:]+S[:br+1]
                else:seq=S
                a=b=None
                def finish(a,b):
                    if a is not None and b is not None and a<b:
                        for s in seq[a:b+1]:caps[s]=min(caps[s],t)
                for j,s in enumerate(seq):
                    if L[s]>t:
                        finish(a,b);a=b=None
                    elif s in ports:
                        if a is None:a=j
                        b=j
                finish(a,b)
        assert all(x<=y for x,y in zip(L,caps))
        return tuple(caps),tuple(seen)

    def latest(self,lower,upper):
        """One common minimum-H0 realization with every cycle latest."""
        L,U=self._box(lower,upper);n=self.n
        caps,external=self.coordinate_caps(L,U)
        H=list(L); B={};Z={}; rep=[]; nominate={}
        for i,S in enumerate(self.sequence):
            if len(self.blocks[i])==1:continue
            d=max(caps[s] for s in S);B[i]=d;Z[i]=max(U[s] for s in S)
            if max(L[s] for s in S)>=d:continue
            a=min(s for s in S if caps[s]>=d)
            if a<n and external[i][a]<d:
                w=min(s for s in S if s<n and s!=a)
                assert caps[w]>=d
                rep.append((i,a,w,d));a=w
            H[a]=max(H[a],d)
            nominate[i]=a
        x=self._flood(H,U)
        assert all(max(x[s] for s in self.sequence[i])==d for i,d in B.items())
        return dict(clocks=x,coordinate_caps=caps,holds=tuple(H),
                    births=B,unconditional_births=Z,replacements=tuple(rep),
                    nominees=nominate,early=max((Z[i]-d for i,d in B.items()),default=F(0)))

    def delay(self,lower,upper,deadlines):
        """If requested lower bounds on cycle births can be met, return them
        using the common latest realization; otherwise return None."""
        R=self.latest(lower,upper)
        if not set(deadlines)<=set(R['births']):raise ValueError("index not a cycle block")
        return R if all(F(d)<=R['births'][i] for i,d in deadlines.items()) else None
