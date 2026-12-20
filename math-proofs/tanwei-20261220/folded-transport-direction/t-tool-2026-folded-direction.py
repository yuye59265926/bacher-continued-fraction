"""A252. Exact discrete transport with certified directional hyperplane pruning.

Input source and target lists of (rational point, probability mass), even
integer p>=2, and planes (rational normal, rational offset), oriented by
normal . x - offset>0. Each plane is pruned only upon *both* folded dominance
tests. Per-plane stability budgets are output even when not pruned.
Returns the physical finite cost, primal and dual for the pruned model.
"""
from fractions import Fraction as F
from heapq import heappush,heappop

def q(x):
    if isinstance(x,float):raise TypeError("use exact rationals")
    return F(x)


def transport(rows,cols,cost,allow=None):
    """Primal/dual exact solution, with an exact check before returning."""
    rows,cols=tuple(map(q,rows)),tuple(map(q,cols))
    m,n=len(rows),len(cols)
    tot=sum(rows,F(0))
    if not m or not n or min(rows+cols)<0 or tot<=0 or tot!=sum(cols,F(0)):
        raise ValueError("marginals must be nonnegative with the same positive mass")
    if allow is None:allow=lambda i,j:True
    graph=[[] for _ in range(m+n+2)]
    S,T=m+n,m+n+1
    def add(a,b,cap,c):
        i=len(graph[a]);j=len(graph[b])
        graph[a].append([b,j,cap,c]);graph[b].append([a,i,F(0),-c])
        return i
    for i,w in enumerate(rows):add(S,i,w,F(0))
    for j,w in enumerate(cols):add(m+j,T,w,F(0))
    edge={}
    for i in range(m):
        for j in range(n):
            if allow(i,j):
                c=q(cost(i,j))
                if c<0:raise ValueError("this implementation uses nonnegative input costs")
                edge[i,j]=(add(i,m+j,tot+1,c),c)
    pots=[F(0)]*(m+n+2)
    left=tot
    while left>0:
        d=[None]*(m+n+2);d[S]=F(0)
        pred=[None]*(m+n+2);heap=[(F(0),S)]
        while heap:
            D,u=heappop(heap)
            if D!=d[u]:continue
            for i,(v,rev,cap,c) in enumerate(graph[u]):
                if cap<=0:continue
                rc=c+pots[u]-pots[v]
                if rc<0:raise ArithmeticError("infeasible reduced costs")
                Dv=D+rc
                if d[v] is None or Dv<d[v]:
                    d[v]=Dv;pred[v]=(u,i);heappush(heap,(Dv,v))
        if d[T] is None:raise ValueError("restricted coupling is infeasible")
        top=max(x for x in d if x is not None)
        pots=[a+(z if z is not None else top) for a,z in zip(pots,d)]
        path=[];b=T
        while b!=S:
            a,i=pred[b];path.append((a,i));b=a
            if len(path)>m+n+1:raise ArithmeticError("non-simple shortest path")
        w=min(graph[a][i][2] for a,i in path)
        for a,i in path:
            b,j,cap,c=graph[a][i]
            graph[a][i][2]-=w;graph[b][j][2]+=w
        left-=w
    alpha=tuple(-x for x in pots[:m]);beta=tuple(pots[m:m+n])
    f={}
    for (i,j),(k,c) in edge.items():
        _,rev,_,_=graph[i][k];z=graph[m+j][rev][2]
        if z:f[i,j]=z
        assert alpha[i]+beta[j]<=c
        assert not z or alpha[i]+beta[j]==c
    assert tuple(sum((w for (a,b),w in f.items() if a==i),F(0)) for i in range(m))==rows
    assert tuple(sum((w for (a,b),w in f.items() if b==j),F(0)) for j in range(n))==cols
    val=sum((edge[i,j][1]*z for (i,j),z in f.items()),F(0))
    assert val==sum((a*w for a,w in zip(alpha,rows)),F(0))+sum((a*w for a,w in zip(beta,cols)),F(0))
    return {"cost":val,"plan":f,"dual":(alpha,beta)}


def _cloud(points):
    P=tuple((tuple(map(q,x)),q(w)) for x,w in points)
    if not P or not P[0][0] or sum((w for x,w in P),F(0))!=1:
        raise ValueError("each cloud must have rational probability total 1")
    d=len(P[0][0])
    if any(len(x)!=d or w<=0 for x,w in P):raise ValueError("inconsistent points or masses")
    return P

def _dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))

def _square(x,y):
    return sum(((a-b)**2 for a,b in zip(x,y)),F(0))

def _plane(data,dim):
    n,b=data;n=tuple(map(q,n));b=q(b)
    if len(n)!=dim or not any(n):raise ValueError("invalid normal")
    n2=_dot(n,n)
    def height(x):return _dot(n,x)-b
    def reflect(x):return tuple(v-2*height(x)*a/n2 for v,a in zip(x,n))
    return height,reflect

def transport_planes(source,target,p,planes=(),prune=True):
    S,T=_cloud(source),_cloud(target)
    dim=len(S[0][0])
    if len(T[0][0])!=dim or type(p) is not int or p<2 or p%2:
        raise ValueError("need common dimension and even integer p>=2")
    rr=[]
    for data in planes:
        ht,ref=_plane(data,dim)
        def fold(C):
            P={};M={}
            for x,w in C:
                z=ht(x)
                if z==0:continue   # splittable equally, hence zero difference
                pool,key=(P,x) if z>0 else (M,ref(x))
                pool[key]=pool.get(key,F(0))+w
            return P,M
        sp,sm=fold(S);tp,tm=fold(T)
        db={x:w-sp.get(x,F(0)) for x,w in sm.items() if sp.get(x,F(0))<w}
        da={x:w-tm.get(x,F(0)) for x,w in tp.items() if tm.get(x,F(0))<w}
        def delta(x,y):
            return _square(x,ref(y))**(p//2)-_square(x,y)**(p//2)
        needT=set(tp)|set(tm);needS=set(sp)|set(sm)
        budget=(sum((w*max((delta(x,y) for y in needT),default=F(0))
                     for x,w in db.items()),F(0))+
                sum((w*max((delta(x,y) for y in needS),default=F(0))
                     for x,w in da.items()),F(0)))
        rr.append((ht,ref,db,da,budget))
    def allow(i,j):
        if not prune:return True
        x,y=S[i][0],T[j][0]
        return not any(not(db or da) and ht(x)<0<ht(y) for ht,ref,db,da,_ in rr)
    c=transport([w for x,w in S],[w for y,w in T],
                lambda i,j:_square(S[i][0],T[j][0])**(p//2),allow)
    reports=[]
    for ht,ref,db,da,budget in rr:
        reverse=weighted=F(0)
        for (i,j),w in c["plan"].items():
            x,y=S[i][0],T[j][0]
            if ht(x)<0<ht(y):
                reverse+=w
                weighted+=w*(_square(x,y)**(p//2)-_square(ref(x),y)**(p//2))
        assert 0<=2*weighted<=budget
        reports.append({"certified":not(db or da),"source_deficit":db,
                        "target_deficit":da,"budget":budget,
                        "reverse_mass":reverse,"weighted_reverse":weighted})
    c["planes"]=tuple(reports)
    return c
