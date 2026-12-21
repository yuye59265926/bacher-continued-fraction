"""A381: exact cyclic Helly witnesses with rational Euclidean edge caps."""
from fractions import Fraction as F
from heapq import heappop, heappush
from math import isqrt


def plus(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def mul(a,c): return tuple(x*c for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def norm2(a): return dot(a,a)


def bounds(rad,bits):
    n=1 << bits
    q=isqrt((rad.numerator*n*n)//rad.denominator)
    x=F(q,n)
    return (x,x) if x*x==rad else (x,F(q+1,n))


def inverse(A):
    n=len(A)
    W=[list(map(F,row))+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        j=next(j for j in range(i,n) if W[j][i])
        W[i],W[j]=W[j],W[i]
        c=W[i][i]; r=W[i]=[x/c for x in W[i]]
        for j in range(n):
            if j!=i and W[j][i]:
                c=W[j][i]; W[j]=[x-c*y for x,y in zip(W[j],r)]
    return tuple(tuple(row[n:]) for row in W)


def geometry(d,B):
    if d<2 or B<1:
        raise ValueError("need dimension >= 2 and at least one diamond")
    k=3*B+1
    P=[(F(2*j),F(0)) for j in range(B+1)]
    P += [(F(2*j+1),F(s)) for j in range(B) for s in (1,-1)]
    edges=[]; nbr=[[] for _ in range(k)]
    for j in range(B):
        for v in (B+1+2*j,B+2+2*j):
            for a,b in ((j,v),(v,j+1)):
                edges.append((a,b)); nbr[a].append(b); nbr[b].append(a)
    owner={}
    def attach(i,delta):
        j=len(P); P.append(plus(P[i],delta)); edges.append((i,j)); owner[j]=i
    for j in range(B):
        attach(B+1+2*j,(0,2)); attach(B+2+2*j,(0,-2))
    attach(0,(-2,0))
    attach(B,(1,F(1,2))); attach(B,(1,F(-1,2)))
    for q in range(2,d):
        base=1+max(map(len,nbr))
        z=[F(base**j,base**k) for j in range(k)]
        P=[x+(z[i if i<k else owner[i]],) for i,x in enumerate(P)]
        for i in range(k):
            out=sum(z[i]-z[j] for j in nbr[i])
            assert out
            attach(i,(F(0),)*q+(out,))
    assert len(edges)==d*k+1 and len(owner)==(d-1)*k+2-B
    return k,tuple(P),tuple(edges),owner


def build(d,B):
    """Build the full rational certificate for the diamond chain."""
    k,P,edges,owner=geometry(d,B)
    vec=tuple(sub(P[b],P[a]) for a,b in edges)
    Q=tuple(norm2(v) for v in vec); energy=sum(Q)
    rows=[]; nbr=[[] for _ in P]
    for (a,b),u in zip(edges,vec):
        row=[F(0)]*(d*k)
        for j in range(d):
            if a<k: row[d*a+j]-=u[j]
            if b<k: row[d*b+j]+=u[j]
        rows.append(tuple(row)); nbr[a].append(b); nbr[b].append(a)
    assert all(sum(q)==0 for q in zip(*rows))
    inv=inverse(rows[:-1]); zero=(F(0),)*d; M=F(0); shifts=[]
    for m in range(len(edges)):
        rhs=tuple(energy-Q[j] if j==m else -Q[j] for j in range(len(edges)))
        zz=tuple(dot(row,rhs[:-1]) for row in inv)
        assert all(dot(row,zz)==q for row,q in zip(rows,rhs))
        z=tuple(zz[d*i:d*i+d] for i in range(k))+(zero,)*len(owner)
        for j,(a,b) in enumerate(edges):
            if j!=m:
                M=max(M,norm2(sub(z[b],z[a]))/Q[j])
        shifts.append(z)
    gaps=[]
    for a,b in owner.items():
        for c in nbr[b]:
            if c!=a:
                gaps.append((norm2(sub(P[a],P[b])),norm2(sub(P[b],P[c])),
                             norm2(sub(P[a],P[c]))))
    assert gaps
    bits=8
    while True:
        tau=min(bounds(u,bits)[0]+bounds(v,bits)[0]-bounds(w,bits)[1] for u,v,w in gaps)
        if tau>0: break
        bits*=2
    t=min(F(1,2),F(1,2)/M,tau/(2*sum(1+q for q in Q)))
    s=1/(1-t/2)
    while True:
        caps=tuple(bounds(q,bits)[1] for q in Q)
        if sum(l*l for l in caps)<s*energy: break
        bits*=2
    return dict(d=d,B=B,k=k,P=P,edges=edges,owner=owner,vec=vec,Q=Q,caps=caps,
                step=t,scale=s,shifts=tuple(shifts),dyadic_bits=bits)


def delete_edge(data,j,release_leaf=False):
    """All other edges pass strictly; optionally unpin a pendant endpoint."""
    D=data; s,t=D["scale"],D["step"]
    X=[mul(plus(p,mul(z,t)),s) for p,z in zip(D["P"],D["shifts"][j])]
    if release_leaf:
        a,b=D["edges"][j]
        if b not in D["owner"]: raise ValueError("not a pendant edge")
        X[b]=plus(X[a],mul(D["vec"][j],F(1,2)))
    return tuple(X)


def verify(D):
    """Verify positive stress, all terminal pairs and all edge deletions."""
    k,d,edges,P,caps,s=(D[x] for x in ("k","d","edges","P","caps","scale"))
    W=0; adj=[[] for _ in P]; force=[[F(0)]*d for _ in P]
    for (a,b),l,U in zip(edges,caps,D["vec"]):
        if l<=0 or U!=sub(P[b],P[a]) or norm2(U)>l*l: return False
        for j,x in enumerate(U):
            force[a][j]-=x; force[b][j]+=x
        W+=norm2(U); adj[a].append((b,l)); adj[b].append((a,l))
    if any(any(x) for x in force[:k]): return False
    val=sum(dot(force[j],P[j])*s for j in D["owner"])
    if not val==s*W>sum(l*l for l in caps): return False
    for i in D["owner"]:
        dist={i:F(0)}; queue=[(F(0),i)]
        while queue:
            l,j=heappop(queue)
            if l!=dist[j]: continue
            for b,t in adj[j]:
                if b not in dist or dist[b]>l+t:
                    dist[b]=l+t; heappush(queue,(l+t,b))
        if any(s*s*norm2(sub(P[i],P[j]))>=dist[j]**2 for j in D["owner"] if j!=i):
            return False
    for j,(a,b) in enumerate(edges):
        X=delete_edge(D,j,release_leaf=b in D["owner"])
        if any(X[i]!=mul(P[i],s) for i in D["owner"] if i!=b):
            return False
        if any(norm2(sub(X[u],X[v]))>=l*l for m,((u,v),l) in enumerate(zip(edges,caps))
               if m!=j or b in D["owner"]):
            return False
    return True
