"""A258: exact three-site envelope on rational cost rows; optional all maximizer polytopes."""
from bisect import bisect_left,bisect_right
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



def _rows(z):
    z=tuple((tuple(map(q,c)),q(w)) for c,w in z)
    if not z or sum((w for c,w in z),F(0))!=1 or any(len(c)!=3 or w<=0 for c,w in z):
        raise ValueError("need cost triples and positive weights totaling 1")
    return z

def _dom(pts,queries,strict=False):
    pts=sorted(pts)
    ys=sorted({y for x,y,w in pts})
    idx={y:i+1 for i,y in enumerate(ys)}
    u=[F(0)]*(len(ys)+1);v=u.copy();out={};i=0
    for x,y,j in sorted(queries):
        while i<len(pts) and pts[i][0]<=x:
            a,b,w=pts[i];k=idx[b];aw=a*w
            while k<len(u):
                u[k]+=w;v[k]+=aw;k+=k&-k
            i+=1
        k=bisect_left(ys,y) if strict else bisect_right(ys,y)
        U=V=F(0)
        while k:
            U+=u[k];V+=v[k];k-=k&-k
        out[j]=(U,V)
    return out

def _prefix(rows):
    g={}
    for k,x,w in rows:g.setdefault(k,[]).append((x,w))
    h={}
    for k,L in g.items():
        L.sort();P=[F(0)]
        for x,w in L:P.append(P[-1]+w)
        h[k]=(tuple(x for x,w in L),P)
    def query(k,x):
        if k not in h:return F(0)
        X,P=h[k]
        return P[bisect_right(X,x)]
    return query

def _faces(B,C):
    rows=[(c[0]-c[2],c[1]-c[2],w) for c,w in B]
    L={}
    L[1]=_dom([(a,a-b,w) for a,b,w in rows],[(s,s-t,i) for i,(s,t) in enumerate(C)])
    L[2]=_dom([(b,b-a,w) for a,b,w in rows],[(t,t-s,i) for i,(s,t) in enumerate(C)])
    L[4]=_dom([(-a,-b,w) for a,b,w in rows],[(-s,-t,i) for i,(s,t) in enumerate(C)])
    q12=_prefix((a-b,a,w) for a,b,w in rows)
    q13=_prefix((a,-b,w) for a,b,w in rows)
    q23=_prefix((b,-a,w) for a,b,w in rows)
    abc={}
    for a,b,w in rows:abc[a,b]=abc.get((a,b),F(0))+w
    out=set()
    for i,(s,t) in enumerate(C):
        common={1:L[1][i][0],2:L[2][i][0],4:L[4][i][0],3:q12(s-t,s),
                5:q13(s,-t),6:q23(t,-s),7:abc.get((s,t),F(0))}
        masks={}
        for j in range(7,0,-1):
            e=common[j]-sum((w for k,w in masks.items() if k&j==j),F(0))
            assert e>=0
            if e:masks[j]=e
        assert sum(masks.values(),F(0))==1
        out.add(tuple(sorted(masks.items())))
    return tuple(sorted(out))

def three_targets(alpha,beta,all_faces=False,max_vertices=1000000):
    A,B=_rows(alpha),_rows(beta)
    if type(max_vertices) is not int or max_vertices<1:raise ValueError("positive vertex guard required")
    R=max(max(c)-min(c) for c,w in A+B)
    X={-R,R};Y={-R,R};Z=set();rows={};const=F(0)
    for data,sgn in ((A,1),(B,-1)):
        for (c1,c2,c3),w in data:
            a,b=c1-c3,c2-c3;d=a-b
            if -R<=a<=R:X.add(a)
            if -R<=b<=R:Y.add(b)
            if -2*R<=d<=2*R:Z.add(d)
            const+=sgn*w*c3
            rows[a,b]=rows.get((a,b),F(0))+sgn*w
    C=set()
    def insert(s,t):
        if -R<=s<=R and -R<=t<=R:
            C.add((s,t))
            if len(C)>max_vertices:raise ValueError("vertex guard exceeded")
    for s in X:
        for t in Y:insert(s,t)
        for d in Z:insert(s,s-d)
    for t in Y:
        for d in Z:insert(t+d,t)
    C=tuple(sorted(C))
    L=_dom([(a,a-b,w) for (a,b),w in rows.items() if w],[(s,s-t,i) for i,(s,t) in enumerate(C)])
    H=_dom([(b,b-a,w) for (a,b),w in rows.items() if w],[(t,t-s,i) for i,(s,t) in enumerate(C)],True)
    vals=tuple(const+L[i][1]-s*L[i][0]+H[i][1]-t*H[i][0] for i,(s,t) in enumerate(C))
    best=max(vals);S,T=C[vals.index(best)]
    choice=tuple(min(range(3),key=lambda j:c[j]-(S,T,0)[j]) for c,w in B)
    nu=tuple(sum((w for (c,w),j in zip(B,choice) if j==i),F(0)) for i in range(3))
    def solve(rows):
        shifts=[min(c) for c,w in rows]
        z=transport([w for c,w in rows],nu,lambda i,j:rows[i][0][j]-shifts[i])
        z["cost"]+=sum((a*w for a,(c,w) in zip(shifts,rows)),F(0))
        f,g=z["dual"];z["dual"]=(tuple(a+b for a,b in zip(f,shifts)),g)
        return z
    ra,rb=solve(A),solve(B)
    assert sum((w*c[j] for (c,w),j in zip(B,choice)),F(0))==rb["cost"]
    assert ra["cost"]-rb["cost"]==best
    ret={"contrast":best,"target":nu,"target_potential":(S,T,F(0)),"beta_witness":choice,
         "vertex_count":len(C),"primal_dual":(ra,rb)}
    if all_faces:ret["worst_target_faces"]=_faces(B,[C[i] for i,v in enumerate(vals) if v==best])
    return ret

def is_worst_target(t,faces):
    t=tuple(map(q,t))
    if len(t)!=3 or sum(t,F(0))!=1 or min(t)<0:return False
    return any(all(sum((t[j] for j in range(3) if mask & (1<<j)),F(0))<=
                   sum((w for part,w in face if mask&part),F(0))
                   for mask in range(1,8)) for face in faces)
