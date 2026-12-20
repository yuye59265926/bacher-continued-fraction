"""A257: exact rectangle rigidity certificate for convexifying a sphere in W2.

verify_sphere_gap(alpha,beta,points,coupling,free,rectangles,ideal_lower)
checks a unit-ball saddle (points=worst tuple, coupling=optimal correlation)
and at least d independent split rectangles involving the strictly interior
zero-residual column and nonzero anchors. Returns exact unit-ball contrast
and a rigorous positive sphere gap. Rational input, stdlib. A rejected
certificate need not mean the costs agree.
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



def _dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))

def _inv(A):
    A=[list(map(q,row))+[F(i==j) for j in range(len(A))] for i,row in enumerate(A)]
    n=len(A)
    for j in range(n):
        idx=next((i for i in range(j,n) if A[i][j]),None)
        if idx is None:raise ValueError("rectangle directions do not span the space")
        A[j],A[idx]=A[idx],A[j]
        h=A[j][j];A[j]=[z/h for z in A[j]]
        for i in range(n):
            if i!=j:
                h=A[i][j];A[i]=[v-h*w for v,w in zip(A[i],A[j])]
    return [row[n:] for row in A]

def verify_sphere_gap(alpha,beta,points,coupling,free,rectangles,ideal_lower=None):
    """Each rectangle is (source row i, source row k, nonzero beta column j),
    the other column being 'free'. There must be d independent rectangles.
    """
    A,B=_cloud(alpha),_cloud(beta);d=len(A[0][0]);n=len(B);m=len(A)
    if len(B[0][0])!=d:raise ValueError("same dimension required")
    Y=tuple(tuple(map(q,y)) for y in points)
    if len(Y)!=n or any(len(y)!=d or _dot(y,y)>1 for y in Y):
        raise ValueError("all witnesses must belong to unit ball")
    G=tuple(tuple(map(q,row)) for row in coupling)
    if len(G)!=m or any(len(z)!=n or min(z)<0 for z in G):
        raise ValueError("bad coupling matrix")
    if (tuple(sum(row,F(0)) for row in G)!=tuple(w for x,w in A) or
        tuple(sum((row[j] for row in G),F(0)) for j in range(n))!=tuple(w for x,w in B)):
        raise ValueError("marginals of saddle candidate are not exact")
    C=[[_dot(x,y) for y in Y] for x,w in A]
    U=max(max(row) for row in C)
    solved=transport([w for x,w in A],[w for x,w in B],lambda i,j:U-C[i][j])
    if sum((G[i][j]*C[i][j] for i in range(m) for j in range(n)),F(0))!=U-solved["cost"]:
        raise ValueError("primal coupling is not maximizing the correlation")
    nrm={}; moment=F(0)
    for j,(b,w) in enumerate(B):
        R=tuple(w*z-sum((G[i][j]*A[i][0][k] for i in range(m)),F(0)) for k,z in enumerate(b))
        moment-=w*_dot(b,b)
        if any(R):
            scale=_dot(R,Y[j])
            if not scale>0 or _dot(Y[j],Y[j])!=1 or any(z!=scale*y for z,y in zip(R,Y[j])):
                raise ValueError("a biased column lacks its supporting sphere point")
            nrm[j]=scale
    moment+=sum((w*_dot(x,x) for x,w in A),F(0))
    if not 0<=free<n or free in nrm or _dot(Y[free],Y[free])>=1:
        raise ValueError("free column must have zero residual and strictly interior witness")
    rec=tuple(rectangles)
    if len(rec)!=d:raise ValueError("need exactly d independent rectangles")
    V=[];rates=[];by={};cells=set();disjoint=True
    for i,k,j in rec:
        if not 0<=i<k<m or j not in nrm:
            raise ValueError("invalid rectangle rows or anchor")
        cur={(i,j),(k,j),(i,free),(k,free)}
        g=min(G[a][b] for a,b in cur)
        if g<=0:raise ValueError("all four entries must be positive")
        disjoint=disjoint and not bool(cur&cells);cells|=cur
        v=tuple(b-a for a,b in zip(A[i][0],A[k][0]))
        if _dot(v,tuple(a-b for a,b in zip(Y[j],Y[free])))!=0:
            raise ValueError("split rectangle is not tight")
        V.append(v);rates.append(g);by.setdefault(j,[]).append(_dot(v,v))
    I=_inv(V)
    def face_ok(delta):
        for l in range(d):
            for sign in (-1,1):
                y=tuple(Y[free][k]+sign*delta*I[k][l] for k in range(d))
                if _dot(y,y)>1:return False
        return True
    if ideal_lower is None:
        norm=max(sum(abs(I[k][l]) for k in range(d)) for l in range(d))
        delta=(1-_dot(Y[free],Y[free]))/(2*norm)
    else:
        delta=q(ideal_lower)
    if not delta>0 or not face_ok(delta):
        raise ValueError("chosen ideal mismatch not certified by cross-polytope vertices")
    M2=sum((len(z)*sum(z,F(0)) for z in by.values()),F(0))
    a=min(nrm.values());c=2*min(rates)/(1 if disjoint else d)
    gap=a*delta*delta/M2 if c*M2>=2*a*delta else c*delta-c*c*M2/(4*a)
    assert gap>0
    return {"ball_contrast":moment+2*sum(nrm.values(),F(0)),"sphere_gap_at_least":gap,
            "ideal_mismatch_at_least":delta,"anchor_lipschitz_squared":M2,
            "disjoint_rectangles":disjoint,"correlation_certificate":solved}

def centered_three_atom_case(dim=2):
    if type(dim) is not int or dim<2:raise ValueError("dimension must be >=2")
    def vec(x,y,extra=None):
        a=[F(0)]*dim;a[0]=q(x);a[1]=q(y)
        if extra is not None:a[extra]=F(1)
        return tuple(a)
    C1=[vec(1,2),vec(2,4)]+[vec(1,2,i) for i in range(2,dim)]
    C2=[vec(-1,2),vec(-2,4)]
    A=[(a,F(1,2*len(C1))) for a in C1]+[(a,F(1,4)) for a in C2]
    G=[(F(1,3*len(C1)),F(0),F(1,6*len(C1))) for _ in C1]
    G += [(F(0),F(1,6),F(1,12)) for _ in C2]
    Y=(vec(1,0),vec(-1,0),vec(0,F(1,2)))
    B=[]
    for j in range(3):
        z=tuple(3*sum((G[i][j]*A[i][0][k] for i in range(len(A))),F(0)) for k in range(dim))
        B.append((tuple(a+b for a,b in zip(z,Y[j])) if j<2 else z,F(1,3)))
    rec=[(0,k,0) for k in range(1,len(C1))]+[(len(C1),len(C1)+1,1)]
    return A,B,Y,G,2,rec
