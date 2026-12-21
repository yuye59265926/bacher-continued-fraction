"""A382: positive Euclidean edge splits and sharp dense Helly witnesses."""
from fractions import Fraction as F
from heapq import heappop, heappush
from itertools import combinations
from math import isqrt


def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def mul(a,c): return tuple(x*c for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def norm(a): return dot(a,a)


def rref(rows,n):
    W=[list(map(F,row)) for row in rows]; p=[]; i=0
    for j in range(n):
        a=next((x for x in range(i,len(W)) if W[x][j]),None)
        if a is None: continue
        W[i],W[a]=W[a],W[i]
        h=W[i][j]; W[i]=r=[x/h for x in W[i]]
        for h in range(len(W)):
            if h!=i and W[h][j]:
                c=W[h][j]; W[h]=[x-c*y for x,y in zip(W[h],r)]
        p.append(j); i+=1
    return W,p


def null(rows,d):
    W,p=rref(rows,d); out=[]
    for j in range(d):
        if j not in p:
            v=[F(0)]*d; v[j]=F(1)
            for i,k in enumerate(p): v[k]=-W[i][j]
            out.append(tuple(v))
    return tuple(out)


def inverse(A):
    n=len(A)
    W,p=rref([list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(A)],n)
    return None if len(p)!=n else tuple(tuple(r[n:]) for r in W)


def beta_max(d,q):
    if d<2 or q<1: raise ValueError("need d>=2,q>=1")
    return q*(q-1)//2-q+1 if q<=d+1 else (d-1)*q+1-d*(d+1)//2


def matrix(P,hidden,edges):
    d=len(P[0]); index={v:j for j,v in enumerate(hidden)}; A=[]; U=[]
    for a,b in edges:
        u=sub(P[b],P[a]); U.append(u); row=[F(0)]*(d*len(hidden))
        if a in index:
            j=d*index[a]; row[j:j+d]=mul(u,-1)
        if b in index:
            j=d*index[b]; row[j:j+d]=u
        A.append(tuple(row))
    return tuple(A),tuple(U)


def stress(A):
    """Positive kernel normalized on first (old retained) edge, or None."""
    inv=inverse(tuple(zip(*A[1:])))
    if inv is None: return None
    eta=(F(1),)+tuple(-dot(r,A[0]) for r in inv)
    assert not any(dot(eta,r) for r in zip(*A))
    return eta if min(eta)>0 else None


def seed(d,q,B):
    if q>d+1 or not 0<=B<=beta_max(d,q): raise ValueError("invalid simplex seed")
    P=[(F(0),)*d]+[tuple(F(i==j) for i in range(d)) for j in range(q-1)]
    E=[(0,j) for j in range(1,q)]; main=[[] for _ in range(q)]; solo=[[] for _ in range(q)]
    for i,j in E: main[i].append(j); main[j].append(i)
    for i,j in list(combinations(range(1,q),2))[:B]:
        E.append((i,j)); main[i].append(j); solo[j].append(i)
    owner={}
    for i in range(q):
        m=[sub(P[i],P[j]) for j in main[i]]
        single=[sub(P[i],P[j]) for j in solo[i]]
        ext=null(m+single,d)
        s=tuple(sum(u[k] for u in m)-sum(u[k] for u in ext) for k in range(d))
        for u in (s,)+tuple(single)+ext:
            assert norm(u)>0
            z=F(1,2)
            while add(P[i],mul(u,z)) in P: z/=2
            owner[len(P)]=i; E.append((i,len(P))); P.append(add(P[i],mul(u,z)))
    H=tuple(range(q)); A,U=matrix(P,H,E); w=stress(A)
    assert w is not None and len(E)==d*q+1
    return dict(d=d,P=tuple(P),edges=tuple(E),hidden=H,owner=owner,w=w,steps=())


def parallel(a,b):
    return dot(a,b)**2==norm(a)*norm(b)


def split(data,s):
    """Replace one internal edge; gain s-1 independent cycles (1 <= s <= d)."""
    p=data; d=p["d"]; E=list(p["edges"]); H=p["hidden"]; P=list(p["P"])
    if not 1<=s<=d or len(H)<d+1:
        raise ValueError("need full hidden affine span")
    assert len(rref([sub(P[j],P[H[0]]) for j in H[1:]],d)[1])==d
    hidden=set(H); j=next(j for j,(a,b) in enumerate(E) if a in hidden and b in hidden)
    u,v=E.pop(j); axis=sub(P[v],P[u]); span=[axis]; other=[]
    for j in H:
        if j in (u,v) or len(span)==s: continue
        vec=sub(P[j],P[u])
        if len(rref(span+[vec],d)[1])>len(span): span.append(vec); other.append(j)
    assert len(span)==s
    t=2
    while True:
        midpoint=add(P[u],mul(axis,F(1,t)))
        if midpoint not in P and not any(
            not parallel(sub(y,x),axis) and parallel(sub(y,x),sub(midpoint,x))
            for x,y in combinations(P,2)):
            break
        t+=1
    w=len(P); P.append(midpoint); H=H+(w,); owner=dict(p["owner"])
    extra=[]
    for ray in null(span,d):
        eta=ray
        while add(midpoint,eta) in P: eta=mul(eta,F(1,2))
        extra.append(len(P)); owner[len(P)]=w; P.append(add(midpoint,eta))
    basis=[sub(sub(P[j],midpoint),mul(axis,dot(sub(P[j],midpoint),axis)/norm(axis)))
           for j in other+extra]
    direction=tuple(sum(v[i] for v in basis) for i in range(d))
    assert len(basis)==d-1 and len(rref(basis,d)[1])==d-1
    neigh=[u,v]+other+extra
    E.extend((w,j) for j in neigh)
    eps=F(1,16)
    while True:
        P[w]=add(midpoint,mul(direction,eps))
        rays=[sub(P[j],P[w]) for j in neigh]
        others=P[:w]+P[w+1:]
        if P[w] not in others and not any(parallel(x,y) for x,y in combinations(rays,2)):
            A,U=matrix(P,H,E); weights=stress(A)
            if weights is not None: break
        eps/=2
    local=weights[-(d+1):]
    assert all(x==eps*sum(local) for x in local[2:])
    return dict(d=d,P=tuple(P),edges=tuple(E),hidden=H,owner=owner,w=weights,
                steps=p["steps"]+((s,eps,local),))


def geometry(d,q,B):
    if not 0<=B<=beta_max(d,q): raise ValueError("cycle rank outside proven range")
    s=min(d+1,q); base=min(B,beta_max(d,s))
    out=seed(d,s,base); remaining=B-base
    for _ in range(q-s):
        j=min(d-1,remaining); out=split(out,j+1); remaining-=j
    assert remaining==0 and len(out["owner"])==(d-1)*q+2-B
    return out


def bounds(q,bits):
    n=1<<bits; x=F(isqrt((q.numerator*n*n)//q.denominator),n)
    return (x,x) if x*x==q else (x,x+F(1,n))


def pair_ratio(P,E,terms,lengths):
    adj=[[] for _ in P]
    for (a,b),l in zip(E,lengths):
        adj[a].append((b,l)); adj[b].append((a,l))
    best=F(0)
    for a in terms:
        D={a:F(0)}; queue=[(F(0),a)]
        while queue:
            l,i=heappop(queue)
            if l!=D[i]: continue
            for j,u in adj[i]:
                j0=l+u
                if j not in D or j0<D[j]:
                    D[j]=j0; heappush(queue,(j0,j))
        for b in terms:
            if b<=a: continue
            if D[b]==0: return None
            best=max(best,norm(sub(P[a],P[b]))/D[b]**2)
    return best


def certify(data):
    """Compile rational caps, full stress certificate and every single deletion."""
    P,H,E,terms,w=(data[k] for k in ("P","hidden","edges","owner","w"))
    d=data["d"]; n=len(H); A,U=matrix(P,H,E)
    sizes=tuple(norm(x) for x in U); W=dot(sizes,w)
    inv=inverse(A[:-1]); assert inv is not None
    assert not any(dot(w,c) for c in zip(*A))
    moves=[]; M=F(0); z0=(F(0),)*d
    for m in range(len(E)):
        rhs=tuple(W/w[j]-q if j==m else -q for j,q in enumerate(sizes))
        zz=tuple(dot(r,rhs[:-1]) for r in inv)
        assert all(dot(r,zz)==b for r,b in zip(A,rhs))
        Z={h:zz[d*i:d*(i+1)] for i,h in enumerate(H)}
        Z=tuple(Z.get(i,z0) for i in range(len(P)))
        for j,(a,b) in enumerate(E):
            if j!=m: M=max(M,norm(sub(Z[b],Z[a]))/sizes[j])
        moves.append(Z)
    bits=8
    while True:
        lower=tuple(bounds(q,bits)[0] for q in sizes)
        r=pair_ratio(P,E,terms,lower)
        if r is not None and r<1: break
        bits*=2
    eps=min(F(1,2),F(1,2)/M,(1-r)/2); s=1/(1-eps/2)
    while True:
        caps=tuple(bounds(q,bits)[1] for q in sizes)
        if sum(x*x*y for x,y in zip(caps,w))<s*W: break
        bits*=2
    return dict(**data,U=U,step=eps,scale=s,caps=caps,moves=tuple(moves))


def delete(C,j,release_leaf=False):
    X=[mul(add(p,mul(z,C["step"])),C["scale"])
       for p,z in zip(C["P"],C["moves"][j])]
    if release_leaf:
        u,v=C["edges"][j]
        if v not in C["owner"]: raise ValueError("not a leaf edge")
        X[v]=add(X[u],mul(C["U"][j],F(1,2)))
    return tuple(X)


def verify(C):
    P,H,E,w,s,caps=(C[k] for k in ("P","hidden","edges","w","scale","caps"))
    A,U=matrix(P,H,E)
    if min(w)<=0 or any(dot(w,q) for q in zip(*A)): return False
    if U!=C["U"] or any(norm(u)>l*l for u,l in zip(U,caps)): return False
    force=[[F(0)]*C["d"] for p in P]
    for (a,b),u,m in zip(E,U,w):
        for j,x in enumerate(u):
            force[a][j]-=m*x; force[b][j]+=m*x
    if any(any(force[i]) for i in H): return False
    cert=sum(s*dot(force[i],P[i]) for i in C["owner"])
    if not cert==s*sum(norm(u)*m for u,m in zip(U,w))>sum(l*l*m for l,m in zip(caps,w)):
        return False
    if s*s*pair_ratio(P,E,C["owner"],caps)>=1: return False
    for j,(a,b) in enumerate(E):
        X=delete(C,j,release_leaf=b in C["owner"])
        if any(X[i]!=mul(P[i],s) for i in C["owner"] if i!=b): return False
        if any(norm(sub(X[u],X[v]))>=l*l for m,((u,v),l) in enumerate(zip(E,caps))
               if m!=j or b in C["owner"]): return False
    return True
