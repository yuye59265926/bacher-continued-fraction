"""A254: exact finite sharp folded-direction budgets, any even p>=2.

Use profile_planes(source,target,p,planes,mode='sharp' or 'osc').
Plane (normal,offset) orientation is positive normal dot point minus offset.
Two-witness 'sharp' can be substantially slower than profile 'osc' on large
supports, but need not inherit a quadratic projection quotient.
Only exact zero on BOTH directed budgets prunes a plane. Stdlib.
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


def _partial(source,sink,penalty,distance):
    S=tuple(source.items());T=tuple(sink.items())
    a=sum(source.values(),F(0));b=sum(sink.values(),F(0))
    if not a:return F(0)
    if not b:return sum((w*penalty(x) for x,w in S),F(0))
    M,N=len(S),len(T)
    def c(i,j):
        if i==M:return F(0)
        if j==N:return penalty(S[i][0])
        return distance(S[i][0],T[j][0])
    return transport([w for x,w in S]+[b],[w for x,w in T]+[a],c)["cost"]


def projective(u,v):
    """Hopf oscillation of the difference of two finite cost profiles."""
    z=[a-b for a,b in zip(u,v)]
    return max(z)-min(z)

def _knots(a,b,c,d):
    # F(t)=min(a,b-t)-min(c,d-t); include internal zero clipping.
    x,y=sorted((b-a,d-c))
    def Ff(t):return min(a,b-t)-min(c,d-t)
    f,g=Ff(x),Ff(y)
    if f*g<0:return (x,y,x-f*(y-x)/(g-f))
    return x,y

def sharp_increment(U,W,V,X):
    """sup_g [positive-part(Ctransform at sigma u minus u) -
            positive-part(Ctransform at sigma v minus v)].
    U,W are costs at u,sigma u; V,X at v,sigma v on the same reflected support.
    """
    if (U,W)==(V,X):return F(0)
    best=F(0)
    for i in range(len(U)):
        for j in range(i,len(U)):
            ts=_knots(W[i],W[j],U[i],U[j])+_knots(X[i],X[j],V[i],V[j])
            for t in ts:
                a=max(F(0),min(W[i],W[j]-t)-min(U[i],U[j]-t))
                b=max(F(0),min(X[i],X[j]-t)-min(V[i],V[j]-t))
                best=max(best,a-b)
    return best

def profile_planes(source,target,p,planes=(),mode="sharp",prune=True):
    S,T=_cloud(source),_cloud(target)
    dim=len(S[0][0])
    if len(T[0][0])!=dim or type(p) is not int or p<2 or p%2:
        raise ValueError("need common dimension and even integer p>=2")
    if mode not in ("osc","sharp"):raise ValueError("mode is osc or sharp")
    cost=lambda x,y:_square(x,y)**(p//2)
    pp=[]
    for plane in planes:
        ht,ref=_plane(plane,dim)
        def fold(C):
            plus={};minus={};shape=set()
            for x,w in C:
                z=ht(x);xr=ref(x);shape.update((x,xr))
                if z==0:continue
                h,u=(plus,x) if z>0 else (minus,xr)
                h[u]=h.get(u,F(0))+w
            return plus,minus,tuple(sorted(shape))
        sp,sm,shapeS=fold(S);tp,tm,shapeT=fold(T)
        def loss(P,M,shape):
            rows={}
            for x in set(P)|set(M):
                y=ref(x)
                rows[x]=(tuple(cost(x,z) for z in shape),tuple(cost(y,z) for z in shape))
            def d(x,y):
                u,w=rows[x];v,X=rows[y]
                return projective(u,v) if mode=="osc" else sharp_increment(u,w,v,X)
            def gamma(x):
                u,w=rows[x]
                return max(b-a for a,b in zip(u,w))
            direct=sum((gamma(x)*max(w-P.get(x,F(0)),F(0)) for x,w in M.items()),F(0))
            ans=_partial(M,P,gamma,d)
            assert 0<=ans<=direct
            return direct,ans
        t0,t1=loss(sp,sm,shapeT);u0,u1=loss(tm,tp,shapeS)
        pp.append((ht,ref,t0,u0,t1,u1))
    def allow(i,j):
        return not prune or not any(a==0 and b==0 and ht(S[i][0])<0<ht(T[j][0])
                                    for ht,ref,_,_,a,b in pp)
    res=transport([w for x,w in S],[w for y,w in T],
                  lambda i,j:cost(S[i][0],T[j][0]),allow)
    out=[]
    for ht,ref,t0,u0,t1,u1 in pp:
        W=mass=F(0)
        for (i,j),w in res["plan"].items():
            x,y=S[i][0],T[j][0]
            if ht(x)<0<ht(y):
                mass+=w;W+=w*(cost(x,y)-cost(ref(x),y))
        assert 2*W<=t1+u1
        out.append({"pointwise_budget":t0+u0,"profile_budget":t1+u1,
                    "profile_pair":(t1,u1),"reverse_mass":mass,
                    "reverse_weighted":W,"certified":t1==0 and u1==0})
    res["planes"]=tuple(out)
    return res
