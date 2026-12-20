"""A256: exact quadratic worst-target envelope over a UNION OF SEGMENTS.

two_atom_segments(alpha,beta,segments) accepts a rational finite alpha,
exactly two distinct beta atoms with positive rational weights, and a finite
union of closed rational segments in any common ambient dimension.
(Endpoint,endpoint) denotes an isolated allowed point. Returns true continuous
optimum, target and exact alpha/beta transport certificates.
"""
from itertools import combinations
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



def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))

def neg(a):
    return tuple(-x for x in a)

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def on(a,v,t):
    return tuple(x+t*y for x,y in zip(a,v))

def _vertices(lines):
    """All vertices in the square of the arrangement of A+B*s+C*t=0."""
    E={(F(0),F(0)),(F(0),F(1)),(F(1),F(0)),(F(1),F(1))}
    for A,B,C in lines:
        for s in (F(0),F(1)):
            if C:
                t=-(A+B*s)/C
                if 0<=t<=1:E.add((s,t))
        for t in (F(0),F(1)):
            if B:
                s=-(A+C*t)/B
                if 0<=s<=1:E.add((s,t))
    for (A,B,C),(D,F0,G) in combinations(lines,2):
        det=B*G-C*F0
        if det:
            s=(C*D-A*G)/det;t=(A*F0-B*D)/det
            if 0<=s<=1 and 0<=t<=1:E.add((s,t))
    return E

def two_atom_segments(alpha,beta,segments,max_pairs=2000):
    A=_cloud(alpha);B=_cloud(beta);dim=len(A[0][0])
    if len(B)!=2 or B[0][0]==B[1][0] or len(B[0][0])!=dim:
        raise ValueError("beta must have precisely two distinct atoms in the same dimension")
    S=tuple((tuple(map(q,u)),tuple(map(q,v))) for u,v in segments)
    if not S or any(len(u)!=dim or len(v)!=dim for u,v in S):
        raise ValueError("nonempty segments in the same dimension required")
    if type(max_pairs) is not int or max_pairs<=0 or len(S)**2>max_pairs:
        raise ValueError("segment-pair guard exceeded")
    (x,b),(y,c)=B
    mean=tuple(sum((a[i]*w for a,w in A),F(0)) for i in range(dim))
    origin=(F(0),)*dim
    offset=sum((w*_square(a,origin) for a,w in A),F(0))-b*_square(x,origin)-c*_square(y,origin)
    diffs=[sub(a,v) for (a,w),(v,t) in combinations(A,2) if a!=v]
    best=None;neval=0
    for u0,u1 in S:
        u=sub(u1,u0)
        for v0,v1 in S:
            v=sub(v1,v0);dv=sub(u0,v0)
            L=set()
            for f in diffs:
                a,j,k=dot(f,dv),dot(f,u),-dot(f,v)
                if j or k:
                    d0=j if j else k
                    L.add((a/d0,j/d0,k/d0))
            cand=_vertices(L);neval+=len(cand)
            for i,j in sorted(cand):
                U=on(u0,u,i);V=on(v0,v,j);d0=sub(U,V)
                r=b;top=F(0)
                for p,w in sorted(((dot(a,d0),w) for a,w in A),reverse=True):
                    w0=min(w,r);top+=w0*p;r-=w0
                    if not r:break
                score=offset+2*(b*dot(x,U)+c*dot(y,V)-dot(mean,V)-top)
                if best is None or score>best[0]:best=(score,U,V)
    score,U,V=best
    target=((U,b),(V,c)) if U!=V else ((U,b+c),)
    def tr(A):
        return transport([w for x,w in A],[w for x,w in target],
                         lambda i,j:_square(A[i][0],target[j][0]))
    ra,rb=tr(A),tr(B)
    assert ra["cost"]-rb["cost"]==score
    assert rb["cost"]==b*_square(x,U)+c*_square(y,V)
    return {"contrast":score,"target":target,"beta_witness":((x,U,b),(y,V,c)),
            "certificates":(ra,rb),"arrangement_vertices":neval}
