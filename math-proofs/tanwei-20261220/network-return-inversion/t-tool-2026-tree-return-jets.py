"""A281: exact tree weights from leaf return derivatives only."""
from fractions import Fraction as F
from functools import lru_cache


def _tree(n,edges):
    E=tuple(tuple(sorted(e)) for e in edges)
    if n<2 or len(E)!=n-1 or len(set(E))!=len(E):
        raise ValueError("require a tree")
    A=[[] for _ in range(n)]
    for e in E:
        if len(e)!=2 or not 0<=e[0]<e[1]<n:
            raise ValueError("bad edge")
        u,v=e
        A[u].append(v)
        A[v].append(u)
    S={0}
    Q=[0]
    while Q:
        for u in A[Q.pop()]:
            if u not in S:
                S.add(u)
                Q.append(u)
    if len(S)!=n:
        raise ValueError("require a connected tree")
    return E,A


def _key(u,v):
    return min(u,v),max(u,v)


def _dirs(A):
    @lru_cache(None)
    def D(v,u):
        x=[D(w,v) for w in A[v] if w!=u]
        if not x:
            return 0,0
        d=1+min(y[0] for y in x)
        return d,max(d,*(y[1] for y in x))
    return D


def peeling_order(n,edges,adjacency=False):
    """Sufficient order and all directed (nearest terminal distance, budget)."""
    E,A=_tree(n,edges)
    D=_dirs(A)
    b=max(min(D(v,u)[1],D(u,v)[1]) for v,u in E)
    return 2*b+1+int(bool(adjacency)),{(v,u):D(v,u) for v,row in enumerate(A) for u in row}


def spider(lengths):
    a=tuple(lengths)
    if len(a)<2 or any(not isinstance(x,int) or x<1 for x in a):
        raise ValueError("at least two positive integer arm lengths")
    E=[]
    j=1
    for s in a:
        v=0
        for _ in range(s):
            E.append((v,j))
            v,j=j,j+1
    return j,tuple(E)


def spider_order(lengths,adjacency=False):
    L=sorted(lengths)
    spider(L)
    b=max(L[-2]-1,(L[-1]+L[0]-1)//2)
    return 2*b+1+int(bool(adjacency))


def spider_witness(lengths):
    """Two positive weight vectors with identical jets below exact order."""
    a=tuple(lengths)
    n,E=spider(a)
    i,j=sorted(range(len(a)),key=lambda i:-a[i])[:2]
    L1,L2=a[i],a[j]
    b=min(a)
    geo=(L1+b-1)//2
    W=[1]*len(E)
    V=W.copy()
    if L2-1>=geo:
        u,v=sum(a[:i]),sum(a[:j])
        W[u],W[v],V[u],V[v]=2,3,3,2
    else:
        z=next(z for z in range(1,L1+1) if min(b+z-1,L1-z)==geo)
        u=sum(a[:i])+z-1
        W[u],V[u]=2,3
    return n,E,tuple(W),tuple(V)


def _mass(n,masses,adjacency):
    if adjacency and masses is not None:
        raise ValueError("mass not used in adjacency model")
    M=(F(1),)*n if masses is None else tuple(map(F,masses))
    if len(M)!=n or min(M)<=0:
        raise ValueError("positive known mass at each vertex")
    return M


def leaf_jets(n,edges,weights,K,masses=None,adjacency=False):
    """Generate derivatives of leaf exp(-tA) diagonals through K."""
    E,A=_tree(n,edges)
    M=_mass(n,masses,adjacency)
    W=dict(zip(E,map(F,weights),strict=True))
    if min(W.values())<=0 or K<0:
        raise ValueError("invalid weights or order")
    out={}
    for v,row in enumerate(A):
        if len(row)!=1:
            continue
        p=[F(i==v) for i in range(n)]
        z=[F(1)]
        for _ in range(K):
            q=[F(0)]*n
            for i,j in E:
                w=W[(i,j)]
                if adjacency:
                    q[i]+=w*p[j]
                    q[j]+=w*p[i]
                else:
                    b=w*(p[i]-p[j])
                    q[i]-=b/M[i]
                    q[j]+=b/M[j]
            p=q
            z.append(p[v])
        out[v]=tuple(z)
    return out


def _inv(a,K):
    b=[F(1)/a[0]]
    for i in range(1,K+1):
        b.append(-sum(a[j]*b[i-j] for j in range(1,min(len(a),i+1)))/a[0])
    return b


def _mul(a,b,K):
    return [sum(a[j]*b[i-j] for j in range(max(0,i+1-len(b)),min(i+1,len(a))))
            for i in range(K+1)]


def recover(n,edges,jets,check=True,masses=None,adjacency=False):
    """Positive Laplacian weights, or positive adjacency weights SQUARED."""
    E,A=_tree(n,edges)
    M=_mass(n,masses,adjacency)
    data={v:tuple(map(F,s)) for v,s in jets.items()}
    if set(data)!={v for v in range(n) if len(A[v])==1} or len({len(s) for s in data.values()})!=1:
        raise ValueError("give same-order jets at all leaves")
    K=len(next(iter(data.values())))-1
    base=2 if adjacency else 1
    if K<base or any(s[0]!=1 for s in data.values()):
        raise ValueError("invalid zeroth moment or order")
    b=(K-base)//2
    D=_dirs(A)

    def diag(v,W):
        return F(0) if adjacency else sum(W[_key(v,u)] for u in A[v])/M[v]

    def sq(v,u,W):
        w=W[_key(v,u)]
        return w if adjacency else w*w/(M[v]*M[u])

    def cav(v,u,W,k):
        a=[F(1)]+[F(0)]*k
        if k:
            a[1]=diag(v,W)
        if k>=2:
            for z in A[v]:
                if z!=u:
                    s=sq(v,z,W)
                    for i,x in enumerate(cav(z,v,W,k-2),2):
                        a[i]-=s*x
        return _inv(a,k)

    @lru_cache(None)
    def peel(v,u):
        if D(v,u)[1]>b:
            raise ValueError("outside directed peeling budget")
        W={}
        J=[]
        for z in A[v]:
            if z!=u:
                p,g=peel(z,v)
                W.update(p)
                if g:
                    J.append(g)
        g=data[v] if v in data else max(J,key=len)
        k=len(g)-1
        assert k>=base
        dv=-g[1]
        if adjacency:
            if dv:
                raise ValueError("nonzero diagonal of adjacency")
            w=g[2]-sum(sq(v,z,W) for z in A[v] if z!=u)
        else:
            w=M[v]*dv-sum(W[_key(v,z)] for z in A[v] if z!=u)
        if w<=0:
            raise ValueError("nonpositive reconstructed edge")
        W[_key(v,u)]=w
        if k<2:
            return W,()
        sigma=sq(v,u,W)
        a=[F(1),dv]+[F(0)]*(k-1)
        for z in A[v]:
            if z!=u:
                s=sq(v,z,W)
                for i,x in enumerate(cav(z,v,W,k-2),2):
                    a[i]-=s*x
        C=[(x-y)/sigma for x,y in zip(a[2:],_inv(g,k)[2:])]
        if C[0]!=1:
            raise ValueError("inconsistent virtual moment")
        h=k-2
        if h<=1:
            return W,tuple(C)
        P=_mul(C,cav(v,u,W,h),h-2)
        den=[F(1),F(0)]+[-sigma*x for x in P]
        return W,tuple(_mul(C,_inv(den,h),h))

    ans=[]
    for v,u in E:
        if D(u,v)[1]<D(v,u)[1]:
            v,u=u,v
        W,_=peel(v,u)
        ans.append(W[_key(v,u)])
    ans=tuple(ans)
    if check:
        W=dict(zip(E,ans))
        if any(tuple(cav(v,-1,W,K))!=g for v,g in data.items()):
            raise ValueError("supplied jets do not agree with recovered weights")
    return ans
