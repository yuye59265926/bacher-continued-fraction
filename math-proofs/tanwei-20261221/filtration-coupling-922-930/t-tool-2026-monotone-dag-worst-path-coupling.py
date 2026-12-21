"""A450: sharp success mass for monotone constraint DAGs.

Input: list of finite rational marginals, each iterable (value,mass);
arcs (i,j,img) request X_j >= g_ij(X_i). img is None for identity,
or a nondecreasing tuple of images of the normalized positive support
of marginal i in ascending order. Only DAGs, and no independence claim.
Outputs exact rational success, full coupling, and a tight path cut.
"""
from fractions import Fraction as F
from collections import defaultdict,deque
from bisect import bisect_right

def marginal(c):
    d=defaultdict(F)
    for v,p in c:
        v,p=F(v),F(p)
        if p<0:raise ValueError("negative mass")
        d[v]+=p
    C=tuple((z,p) for z,p in sorted(d.items()) if p)
    if sum(p for z,p in C)!=1:raise ValueError("mass must sum to one")
    return C

def couple_equal(D,p):
    """Common quantile parameter on measure of mass p."""
    if not p:return ()
    ans=[];j=[0]*len(D);a=[row[0][1] for row in D]
    while p:
        q=min(a)
        assert 0<q<=p
        ans.append((tuple(row[k][0] for row,k in zip(D,j)),q))
        p-=q
        for i in range(len(D)):
            a[i]-=q
            if p and not a[i]:
                j[i]+=1;a[i]=D[i][j[i]][1]
    return tuple(ans)

def monotone_dag(marginals,arcs):
    M=tuple(map(marginal,marginals));n=len(M)
    if n<1:raise ValueError("no marginal")
    I=[[] for _ in M];O=[[] for _ in M];maps={}
    for u,v,g in arcs:
        if not (0<=u<n and 0<=v<n and u!=v) or (u,v) in maps:
            raise ValueError("invalid or repeated arc")
        g=tuple(z for z,p in M[u]) if g is None else tuple(map(F,g))
        if len(g)!=len(M[u]) or any(a>b for a,b in zip(g,g[1:])):
            raise ValueError("images must be nondecreasing on positive support")
        maps[u,v]=g;I[v].append(u);O[u].append(v)
    k=[len(a) for a in I];D=deque(i for i,q in enumerate(k) if q==0);T=[]
    while D:
        u=D.popleft();T.append(u)
        for v in O[u]:
            k[v]-=1
            if k[v]==0:D.append(v)
    if len(T)!=n:raise ValueError("need an acyclic digraph")
    H=[None]*n;A=[None]*n
    for v in T:
        out=[];origin=[];old=F(0);link=None
        for k,(x,b) in enumerate(M[v]):
            new=old+b
            for u in I[v]:
                j=bisect_right(maps[u,v],x)-1
                y=H[u][j] if j>=0 else F(0)
                if y<new:new=y;link=(u,j,k)
            assert old<=new
            out.append(new);origin.append(link);old=new
        H[v]=tuple(out);A[v]=tuple(origin)
    t=min(range(n),key=lambda i:H[i][-1]);p=H[t][-1];k=len(M[t])-1
    chain=[]
    # Every slab is support index (lower-exclusive, higher-inclusive).
    # The final slab ends at the maximum support (no effective upper bound).
    while True:
        if k<0 or A[t][k] is None:
            chain.append((t,-1,k));break
        u,j,s=A[t][k];chain.append((t,s,k));t,k=u,j
    chain=tuple(reversed(chain))
    upper=sum(sum(w for z,w in M[i][a+1:b+1]) for i,a,b in chain)
    assert p==upper

    plus=[];minus=[]
    for m,C in zip(M,H):
        left=[];right=[];old=F(0)
        for (x,w),q in zip(m,C):
            h=min(p,q)-min(p,old);old=q
            if h:left.append((x,h))
            if h<w:right.append((x,w-h))
        plus.append(left);minus.append(right)
    ok_atoms=couple_equal(plus,p)
    remainder=couple_equal(minus,1-p)
    atoms=ok_atoms+remainder
    image={(u,v):dict(zip((z for z,p in M[u]),vals)) for (u,v),vals in maps.items()}
    def good(x):
        return all(x[v]>=f[x[u]] for (u,v),f in image.items())
    assert all(good(x) for x,m in ok_atoms)
    assert sum(m for x,m in atoms if good(x))==p
    return dict(mass=p,atoms=atoms,success_atoms=ok_atoms,cdf=tuple(H),
                tight_slabs=chain,supports=tuple(tuple(x for x,m in Z) for Z in M))
