"""A302: uniform perfect matchings on planar cubic prism chains.
Exact graph, finite two-state gluing, covariance certificate. Standard library.
"""
from fractions import Fraction as F
from itertools import combinations

# l,r,a,b,w,z,c,d = 0,...,7. l,r are the degree-two ports.
BLOCK=tuple(sorted({(0,1),(0,2),(1,3),(2,3),(2,4),(3,5),
                    (4,6),(4,7),(5,6),(5,7),(6,7)}))


def matchings(n, edges, absent=()):
    """Small-graph independent perfect matching enumeration; edge IDs out."""
    adj=[[] for _ in range(n)]
    for k,(u,v) in enumerate(edges):
        adj[u].append((v,k)); adj[v].append((u,k))
    mask=((1<<n)-1) ^ sum(1<<i for i in absent)
    def dfs(S):
        if not S:
            yield ()
            return
        counts=[]
        cur=S
        while cur:
            bit=cur&-cur; cur^=bit
            u=bit.bit_length()-1
            ns=[(v,k) for v,k in adj[u] if S>>v&1]
            if not ns:
                return
            counts.append((len(ns),u,ns))
        _,u,ns=min(counts)
        for v,e in ns:
            for p in dfs(S ^ (1<<u) ^ (1<<v)):
                yield (e,)+p
    yield from dfs(mask)


def block_laws():
    def bits(m):
        return tuple(int(i in m) for i in range(len(BLOCK)))
    full=tuple(bits(m) for m in matchings(8,BLOCK))
    empty=tuple(bits(m) for m in matchings(8,BLOCK,(0,1)))
    return full,empty


def moments(law):
    n=len(law[0])
    mu=tuple(F(sum(x[i] for x in law),len(law)) for i in range(n))
    cov=tuple(tuple(F(sum(x[i]*x[j] for x in law),len(law))-mu[i]*mu[j]
                    for j in range(n)) for i in range(n))
    return mu,cov


def graph(m):
    """Return (number_of_vertices, edges, per-rung block IDs, wire IDs,
    two triangle edge IDs indexed by the opposite vertex)."""
    if m<1:
        raise ValueError("positive chain length")
    E=[]
    def add(a,b):
        k=len(E)
        E.append(tuple(sorted((a,b))))
        return k
    tri=[]
    for j in range(3):
        a,b=(j+1)%3,(j+2)%3
        tri.append((add(a,b),add(3+a,3+b)))
    blocks=[]; wires=[]
    for j in range(3):
        each=[]; wire=[]; previous=j
        for i in range(m):
            base=6+8*(m*j+i)
            each.append(tuple(add(base+u,base+v) for u,v in BLOCK))
            wire.append(add(previous,base))
            previous=base+1
        wire.append(add(previous,3+j))
        blocks.append(tuple(each)); wires.append(tuple(wire))
    return 6+24*m,tuple(E),tuple(blocks),tuple(wires),tuple(tri)


def law_parameters(m):
    """(Z, number per 1-rung state, number in 3-rung state, p_three,p_rung)."""
    a,b=3**m*5**(2*m),3**(3*m)
    Z=3*a+b
    return Z,a,b,F(b,Z),F(a+b,Z)


def covariance(m, full_matrix=True):
    """Uniform mean, optionally full exact covariance via local mixing."""
    n,E,blocks,wires,tri=graph(m)
    _,a,b,p,r=law_parameters(m)
    F0,F1=map(moments,block_laws())
    s=len(E)
    c=[[F(0)]*s for _ in E] if full_matrix else None
    mu=[F(0)]*s
    cond=[]
    for logic in (0,1,2,3):
        row=[F(0)]*s
        for j in range(3):
            selected=int(j==logic or logic==3)
            for k in wires[j]:
                row[k]=F(selected)
            for k in tri[j]:
                row[k]=F(int(j==logic))
            for ids in blocks[j]:
                for i,k in enumerate(ids):
                    row[k]=(F1 if selected else F0)[0][i]
        cond.append(row)
    ps=((1-p)/3,)*3+(p,)
    for w,row in zip(ps,cond):
        for i,v in enumerate(row):
            mu[i]+=w*v
    if not full_matrix:
        return tuple(mu)
    for w,row in zip(ps,cond):
        d=[v-v0 for v,v0 in zip(row,mu)]
        for i in range(s):
            for j in range(i+1):
                c[i][j]+=w*d[i]*d[j]
    local=[[r*F1[1][i][j]+(1-r)*F0[1][i][j] for j in range(len(BLOCK))]
            for i in range(len(BLOCK))]
    for chain in blocks:
        for ids in chain:
            for i,k in enumerate(ids):
                for j,l in enumerate(ids[:i+1]):
                    c[k][l]+=local[i][j]
    for i in range(s):
        for j in range(i):
            c[j][i]=c[i][j]
    return tuple(mu),tuple(tuple(c0) for c0 in c)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def solve(A,B):
    rows=[[F(v) for v in a]+[F(b)] for a,b in zip(A,B)]
    n=len(rows)
    for j in range(n):
        i=next(i for i in range(j,n) if rows[i][j])
        rows[i],rows[j]=rows[j],rows[i]
        w=rows[j][j]
        rows[j]=[v/w for v in rows[j]]
        for i in range(n):
            if i!=j:
                w=rows[i][j]
                rows[i]=[a-w*b for a,b in zip(rows[i],rows[j])]
    return tuple(r[-1] for r in rows)


def local_certificate():
    full,external=block_laws()
    basis=[]
    for x in full[1:]:
        v=tuple(a-b for a,b in zip(x,full[0]))
        if v in basis:
            continue
        try:
            G=[[dot(a,b) for b in basis+[v]] for a in basis+[v]]
            solve(G,[0]*len(G))
        except StopIteration:
            continue
        basis.append(v)
    mean0=moments(full)[0];mean1=moments(external)[0]
    d=tuple(b-a for a,b in zip(mean0,mean1))
    G=[[dot(a,b) for b in basis] for a in basis]
    alpha=solve(G,[dot(a,d) for a in basis])
    residual=tuple(v-sum(t*b[i] for t,b in zip(alpha,basis))
                   for i,v in enumerate(d))
    return tuple(basis),d,residual,dot(residual,residual)


def mode_certificate(m):
    """Exact covariance rank, compressed Rayleigh, and projected cut norm."""
    _,_,_,p,_=law_parameters(m)
    basis,d,res,kappa=local_certificate()
    gsum=m*(1+kappa)+F(3,2)
    gperp=m*(1+kappa)+3
    return {"rank":3*m*len(basis)+3, "kappa":kappa,
            "projected_cut_norm2":3/gsum,
            "compressed_small":4*p*(1-p)*gsum/3,
            "compressed_other":(1-p)*gperp/3}
