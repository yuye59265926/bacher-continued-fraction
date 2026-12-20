"""A251: arbitrary-angle mirrored V transport; exact finite primal-dual proof.

mirror_atomic(p,k,reference,contamination): reference radial atoms with
mass 1; contamination atoms carry the ACTUAL t probability, 0<t<1.
mirror_histogram(cdf,p,k,contamination,cells): exact rational enclosure
of ambient W_p^p for the continuous positive histogram and exact atoms.
Use even integer p, -1<=k<1, rational data. Standard library only.
"""
from bisect import bisect_right
from fractions import Fraction as F
from heapq import heappush,heappop

def q(x):
    if isinstance(x,float):raise TypeError("use exact rationals")
    return F(x)

def parameters(p,k):
    k=q(k)
    if type(p) is not int or p<2 or p%2 or not -1<=k<1:
        raise ValueError("use even integer p>=2 and -1<=k<1")
    return k

def cross(p,k,x,y):
    return (x*x+y*y-2*k*x*y)**(p//2)

def pair_saving(p,k,x,y):
    k=parameters(p,k);x,y=q(x),q(y)
    return (cross(p,k,x,x)+cross(p,k,y,y))/2-cross(p,k,x,y)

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

def mirror_atomic(p,k,reference,contamination):
    k=parameters(p,k)
    R=tuple((q(u),q(w)) for u,w in reference)
    E=tuple((q(u),q(w)) for u,w in contamination)
    t=sum((w for u,w in E),F(0))
    if sum((w for u,w in R),F(0))!=1 or not 0<t<1 or any(u<0 or w<=0 for u,w in R+E):
        raise ValueError("need positive reference masses totaling 1 and atom pollution total 0<t<1")
    lam=(1-t)/2
    U=tuple(sorted({u for u,w in R+E}))
    rho=[lam*sum((w for x,w in R if x==u),F(0)) for u in U]
    eta=[sum((w for x,w in E if x==u),F(0)) for u in U]
    base=tuple((side,u,w) for side in (0,1) for u,w in zip(U,rho) if w)
    extra=tuple((0,u,w) for u,w in zip(U,eta) if w)
    S=base+extra;T=base+tuple((1,u,w) for _,u,w in extra)
    def cost(i,j):
        a,u,_=S[i];b,v,_=T[j]
        return abs(u-v)**p if a==b else cross(p,k,u,v)
    def allow(i,j):
        a,u,_=S[i];b,v,_=T[j]
        return not (a==1 and b==0 and (u!=0 or v!=0))
    z=transport([w for a,u,w in S],[w for a,u,w in T],cost,allow)
    z.update({"source":S,"target":T})
    return z

def mirror_histogram(knots,p,k,contamination,cells=12):
    k=parameters(p,k)
    if type(cells) is not int or cells<1:raise ValueError("positive cell count required")
    E=tuple((q(u),q(w)) for u,w in contamination)
    xy=tuple((q(x),q(y)) for x,y in knots)
    if len(xy)<2 or xy[0]!=(0,0) or xy[-1][1]!=1:
        raise ValueError("CDF needs to start at (0,0) and end at mass 1")
    x,y=tuple(zip(*xy))
    if any(a>=b for u in (x,y) for a,b in zip(u,u[1:])):
        raise ValueError("radius and cumulative mass must strictly increase")
    L=x[-1]
    if any(not 0<=u<=L for u,w in E):raise ValueError("pollution atoms outside radial interval")
    grid=sorted(set(x)|{L*i/cells for i in range(cells+1)})
    R=[];mean=F(0)
    for a,b in zip(grid,grid[1:]):
        c=(a+b)/2;i=bisect_right(x,c)-1
        w=(y[i+1]-y[i])*(b-a)/(x[i+1]-x[i])
        R.append((c,w));mean+=w*(b-a)/4
    z=mirror_atomic(p,k,R,E)
    t=sum((w for u,w in E),F(0))
    # Euclidean distance between points of the entire support is <= 2L.
    err=2*(1-t)*p*(2*L)**(p-1)*mean
    return {"lo":max(F(0),z["cost"]-err),"hi":z["cost"]+err,
            "discrete":z,"mean_radial_quantization":mean,"error":err}
