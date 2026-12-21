"""A449: minimum H0, then weighted H1, in graph clock boxes.

Graph coordinates are vertices followed by gates in the given edge order.
All real choices can be rounded up to the endpoint grid for the supported
nonnegative secondary objective. Give bags+tree_edges of a width-w tree
decomposition, or omit them for an expensive one-bag decomposition.
Exact rational Python 3 standard library.
"""
from fractions import Fraction as F
from collections import defaultdict

def canonical(P):
    return tuple(sorted(tuple(sorted(B)) for B in P if B))

def merge(P,u,v):
    i=next(j for j,B in enumerate(P) if u in B)
    j=next(j for j,B in enumerate(P) if v in B)
    if i==j:return P,1
    return canonical([B for k,B in enumerate(P) if k not in (i,j)]+[P[i]+P[j]]),0

def join_parts(P,Q):
    R=P
    for B in Q:
        for v in B[1:]:
            R,_=merge(R,B[0],v)
    return R

class ClockTreeDP:
    def __init__(self,n,edges,bags=None,tree_edges=None):
        if n<1:raise ValueError("need a vertex")
        self.n=n
        self.E=tuple(tuple(e) for e in edges);self.N=n+len(self.E)
        if any(not(0<=u<n and 0<=v<n and u!=v) for u,v in self.E):
            raise ValueError("bad graph edge")
        if len({tuple(sorted(e)) for e in self.E})!=len(self.E):
            raise ValueError("graph must be simple")
        if bags is None:
            bags=(tuple(range(n)),);tree_edges=()
        if tree_edges is None:raise ValueError("missing decomposition edges")
        self.bags=tuple(tuple(sorted(set(h))) for h in bags)
        D=self.bags;k=len(D);tree_edges=tuple(tree_edges)
        if k<1 or len(tree_edges)!=k-1:raise ValueError("not a tree decomposition")
        N=[[] for _ in D]; counts=[0]*n
        for i,B in enumerate(D):
            for v in B:
                if not 0<=v<n:raise ValueError("bad bag entry")
                counts[v]+=1
        if min(counts)==0:raise ValueError("uncovered vertex")
        inside=[0]*n
        for a,b in tree_edges:
            if not(0<=a<k and 0<=b<k and a!=b):raise ValueError("bad bag tree edge")
            N[a].append(b);N[b].append(a)
            for v in set(D[a]).intersection(D[b]):inside[v]+=1
        if any(x!=y-1 for x,y in zip(inside,counts)):
            raise ValueError("a vertex's bags are disconnected")
        par=[None]*k;par[0]=-1;order=[0]
        for a in order:
            for b in N[a]:
                if b==par[a]:continue
                if par[b] is not None:raise ValueError("bag graph cycle")
                par[b]=a;order.append(b)
        if len(order)!=k:raise ValueError("bag graph disconnected")
        occ=[set() for _ in range(n)]
        for i,B in enumerate(D):
            for v in B:occ[v].add(i)
        edges_at=[[] for _ in D]
        for i,(u,v) in enumerate(self.E):
            S=occ[u]&occ[v]
            if not S:raise ValueError("edge has no common bag")
            edges_at[min(S)].append(i)
        self.nodes=[]
        def new(kind,ch,v,B):
            self.nodes.append((kind,ch,v,tuple(sorted(B))));return len(self.nodes)-1
        def adjust(i,B):
            have=set(self.nodes[i][3]);want=set(B)
            for v in sorted(have-want):
                have.remove(v);i=new('forget',(i,),v,have)
            for v in sorted(want-have):
                have.add(v);i=new('vertex',(i,),v,have)
            return i
        R={}
        for a in reversed(order):
            l=[adjust(R[b],D[a]) for b in N[a] if b!=par[a]]
            if not l:l=[adjust(new('leaf',(),None,()),D[a])]
            i=l[0]
            for j in l[1:]:i=new('join',(i,j),None,D[a])
            for e in edges_at[a]:i=new('edge',(i,),e,D[a])
            R[a]=i
        self.root=adjust(R[0],())

    def box(self,lower,upper):
        L,U=tuple(map(F,lower)),tuple(map(F,upper))
        if len(L)!=self.N or len(U)!=self.N or any(x>y for x,y in zip(L,U)):
            raise ValueError("bad clock box")
        return L,U

    def profile(self,x,grid):
        ans=[]
        for t in grid:
            alive={i for i in range(self.n) if x[i]<=t}
            P=canonical([(i,) for i in alive]);m=0
            for k,(u,v) in enumerate(self.E,self.n):
                if u in alive and v in alive and x[k]<=t:
                    P,_=merge(P,u,v);m+=1
            ans.append((len(P),m-len(alive)+len(P)))
        return tuple(ans)

    def optimize(self,lower,upper,weights=None):
        L,U=self.box(lower,upper)
        grid=tuple(sorted(set(L+U)));K=len(grid)
        if weights is None:w=(F(1),)*K
        else:w=tuple(map(F,weights))
        if len(w)!=K or min(w)<0:raise ValueError("one nonnegative weight per endpoint")
        vals=[tuple(k for k,t in enumerate(grid) if a<=t<=b) for a,b in zip(L,U)]
        tables=[]
        for step,(kind,children,v,B) in enumerate(self.nodes):
            hit={}
            def put(key,cost,how):
                if key not in hit or cost<hit[key][0]:hit[key]=(cost,how)
            if kind=='leaf':
                put(((),((),)*K),(0,F(0)),())
            elif kind=='join':
                i,j=children;by=defaultdict(list)
                for (lv,Q),(cc,_) in tables[j].items():
                    by[lv].append((Q,cc))
                for (lv,P),(a,_) in tables[i].items():
                    for Q,b in by[lv]:
                        R=tuple(join_parts(p,q) for p,q in zip(P,Q))
                        excess=sum(w[t]*(sum(map(len,P[t]))-len(P[t])-len(Q[t])+len(R[t]))
                                   for t in range(K))
                        put((lv,R),(a[0]+b[0],a[1]+b[1]+excess),((lv,P),(lv,Q)))
            else:
                i=children[0];Bi=self.nodes[i][3]
                for (lv,P),(c,_) in tables[i].items():
                    info=dict(zip(Bi,lv));key=(lv,P)
                    if kind=='vertex':
                        for t0 in vals[v]:
                            info[v]=t0
                            R=tuple(canonical(p+((v,),)) if t>=t0 else p
                                    for t,p in enumerate(P))
                            put((tuple(info[u] for u in B),R),c,(key,t0))
                    elif kind=='forget':
                        R=tuple(canonical([tuple(u for u in G if u!=v) for G in p])
                                for p in P)
                        done=sum(len(p)-len(q) for p,q in zip(P,R))
                        put((tuple(info[u] for u in B),R),(c[0]+done,c[1]),(key,))
                    else:
                        u,z=self.E[v];e=self.n+v
                        for t0 in vals[e]:
                            start=max(t0,info[u],info[z])
                            X=[merge(p,u,z) if t>=start else (p,0) for t,p in enumerate(P)]
                            R=tuple(p for p,d in X)
                            paid=sum(w[t]*d for t,(p,d) in enumerate(X))
                            put((lv,R),(c[0],c[1]+paid),(key,t0))
            tables.append(hit)
        goal=((),((),)*K);x=[None]*self.N;stack=[(self.root,goal)]
        c=tables[self.root][goal][0]
        while stack:
            a,key=stack.pop()
            kind,ch,v,B=self.nodes[a];how=tables[a][key][1]
            if kind=='leaf':continue
            if kind=='join':stack.extend(zip(ch,how));continue
            stack.append((ch[0],how[0]))
            if kind in ('vertex','edge'):
                e=v if kind=='vertex' else self.n+v
                assert x[e] is None or x[e]==grid[how[1]]
                x[e]=grid[how[1]]
        assert all(a<=b<=c0 for a,b,c0 in zip(L,x,U))
        profile=self.profile(x,grid)
        assert (sum(a for a,b in profile),sum(q*b for q,(a,b) in zip(w,profile)))==c
        return dict(grid=grid,clocks=tuple(x),profile=profile,cost=c,
                    max_states=max(map(len,tables)))

    def simultaneous(self,lower,upper):
        """Does any minimum-H0 clock realize all H1 pointwise minima?"""
        S=self.optimize(lower,upper);K=len(S['grid'])
        m=[]; clocks=[]
        for k in range(K):
            q=self.optimize(lower,upper,[int(i==k) for i in range(K)])
            m.append(q['profile'][k][1]);clocks.append(q['clocks'])
        gap=S['cost'][1]-sum(m)
        assert gap>=0
        return dict(possible=gap==0,lower_envelope=tuple(m),gap=gap,witness=S,coordinate_witnesses=tuple(clocks))
