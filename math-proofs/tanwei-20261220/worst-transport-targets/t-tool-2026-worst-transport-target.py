"""A255. Exact worst-target transport contrast with a finite allowed set.

worst_target(alpha,beta,allowed,p=2) returns
max_nu [W_p(alpha,nu)^p - W_p(beta,nu)^p], nu supported on allowed.
Input measures are (point,probability) rational atomic, and p even >=2.
Enumeration in the number of distinct beta atoms; size guards, no scipy.
segment_target handles the entire closed segment at p=2, not a point sample.
"""
from itertools import product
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


def _prepare(alpha,beta):
    A=_cloud(alpha);raw=_cloud(beta)
    d=len(A[0][0])
    if len(raw[0][0])!=d:raise ValueError("same point dimension required")
    B={}
    for x,w in raw:B[x]=B.get(x,F(0))+w
    return A,tuple(sorted(B.items())),d

def _values(A,nu,p):
    def c(i,j):return _square(A[i][0],nu[j][0])**(p//2)
    return transport([w for x,w in A],[w for y,w in nu],c)

def _cost(A,nu,p):
    if len(nu)==1:
        return sum((w*_square(x,nu[0][0])**(p//2) for x,w in A),F(0))
    if len(nu)==2:
        x,y=nu[0][0],nu[1][0];m=nu[0][1]
        table=sorted((_square(z,x)**(p//2)-_square(z,y)**(p//2),_square(z,y)**(p//2),w)
                     for z,w in A)
        val=sum((b*w for a,b,w in table),F(0))
        for a,b,w in table:
            l=min(w,m);val+=l*a;m-=l
            if not m:break
        return val
    return _values(A,nu,p)["cost"]

def worst_target(alpha,beta,allowed,p=2,max_maps=25000):
    A,B,d=_prepare(alpha,beta)
    Y=tuple(sorted({tuple(map(q,y)) for y in allowed}))
    if not Y or any(len(y)!=d for y in Y) or type(p) is not int or p<2 or p%2:
        raise ValueError("nonempty allowed points of same dimension and even integer p>=2")
    n=len(Y)**len(B)
    if type(max_maps) is not int or max_maps<=0 or n>max_maps:
        raise ValueError("deterministic witness enumeration exceeds limit")
    cache={}
    cb=[tuple(_square(x,y)**(p//2) for y in Y) for x,w in B]
    for plan in product(range(len(Y)),repeat=len(B)):
        weights={};raw=F(0)
        for i,((x,w),j) in enumerate(zip(B,plan)):
            weights[j]=weights.get(j,F(0))+w;raw+=w*cb[i][j]
        key=tuple(sorted(weights.items()))
        if key not in cache or raw<cache[key][0]:cache[key]=(raw,plan)
    best=None
    for key,(raw,plan) in cache.items():
        nu=tuple((Y[j],w) for j,w in key)
        c=_cost(A,nu,p)
        if best is None or c-raw>best[0]:best=(c-raw,nu,plan,c,raw)
    gain,nu,plan,ca,cb=best
    za,zb=_values(A,nu,p),_values(B,nu,p)
    assert za["cost"]==ca and zb["cost"]==cb and ca-cb==gain
    return {"contrast":gain,"target":nu,"beta_witness":tuple((x,Y[j],w) for (x,w),j in zip(B,plan)),
            "plans_and_duals":(za,zb),"maps":n,"distinct_targets":len(cache)}

def segment_target(alpha,beta,y0,y1):
    A,B,d=_prepare(alpha,beta)
    y0,y1=tuple(map(q,y0)),tuple(map(q,y1))
    if len(y0)!=d or len(y1)!=d:raise ValueError("invalid endpoints")
    v=tuple(y-x for x,y in zip(y0,y1))
    def dot(x,y):return sum((a*b for a,b in zip(x,y)),F(0))
    AA=sorted((dot(x,v),w) for x,w in A)
    BB=sorted((dot(x,v),w) for x,w in B)
    a=b=0;wa=AA[a][1];wb=BB[b][1];parts=[]
    while a<len(AA) and b<len(BB):
        q0=min(wa,wb)
        parts.append((q0,BB[b][0]-AA[a][0]))
        wa-=q0;wb-=q0
        if wa==0:
            a+=1
            if a<len(AA):wa=AA[a][1]
        if wb==0:
            b+=1
            if b<len(BB):wb=BB[b][1]
    val=F(0);length=F(0);best=F(0);best_l=F(0)
    for w,c in reversed(parts):
        val+=w*c;length+=w
        if val>best:best,best_l=val,length
    base=sum((w*_square(x,y0) for x,w in A),F(0))-sum((w*_square(x,y0) for x,w in B),F(0))
    nu=([(y0,1-best_l)] if best_l<1 else [])+([(y1,best_l)] if best_l>0 else [])
    assert base+2*best==_cost(A,nu,2)-_cost(B,nu,2)
    return {"contrast":base+2*best,"target":tuple(nu)}

def net_upper(discrete_value,p,R,delta):
    """Valid if Y is covered by the finite allowed net within delta, and all
    alpha,beta points are within R of all net points. Coverage is external."""
    val,R,delta=q(discrete_value),q(R),q(delta)
    if type(p) is not int or p<1 or min(R,delta)<0:raise ValueError("invalid bounds")
    return val+2*p*(R+delta)**(p-1)*delta
