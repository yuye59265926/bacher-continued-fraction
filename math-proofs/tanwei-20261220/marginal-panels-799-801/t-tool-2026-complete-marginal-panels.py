"""A323: complete overlapping k-way panels under uninformative coordinates.
Python 3.10+, standard library; exact design and exact finite table reduction.
"""
from fractions import Fraction as F
from itertools import combinations


def _validate(n,k,r):
    if not (3<=k<=n and 0<=r<=min(n-3,k-2)):
        raise ValueError("requires 3<=k<=n and 0<=r<=min(n-3,k-2)")


def min_panels(n,k,r):
    """Exact fixed uniform-block count for k>=r+2 in the stated domain."""
    _validate(n,k,r)
    if r==0:
        return (n-1+k-2)//(k-1)
    if n==k:
        return 1
    if k==r+2 and n==k+1:
        return 4
    b=2*k-r-1
    return (2*n+b-1)//b


def cyclic_multigraph(t,s):
    """Edges with multiplicity in an s-edge-connected t-node multigraph.
    t>=3 and s>=2. Edges are individually labeled by list location.
    """
    if t<3 or s<2:
        raise ValueError("t>=3, s>=2 required")
    q,odd=divmod(s,2)
    a=[(i,(i+1)%t) for _ in range(q) for i in range(t)]
    if odd:
        h=t//2
        a += [(i,i+h) for i in range(h+(t%2))]
    return tuple(a)


def make_panels(n,k,r):
    """Return (actual labeled k-blocks, construction metadata).
    Certificate proof is in #800. Does not enumerate all deleted supports.
    """
    t=min_panels(n,k,r)
    if t==1:
        return (tuple(range(n)),),{"mode":"single"}
    if r==0:
        blocks=[]
        i=1
        while i<n:
            fresh=list(range(i,min(i+k-1,n)))
            prior=list(range(k-1-len(fresh)))
            blocks.append((0,)+tuple(j+1 for j in prior)+tuple(fresh))
            i+=len(fresh)
        assert len(blocks)==t and all(len(set(B))==k for B in blocks)
        return tuple(blocks),{"mode":"common-star"}
    d=r+1
    if k==r+2 and n==k+1:
        return tuple(tuple(j for j in range(n) if j!=i) for i in range(4)),{"mode":"four-omissions"}
    if t==2:
        return (tuple(range(k)),tuple(range(n-k,n))),{"mode":"two-overlap"}
    critical=k==d+1
    allowed=tuple(range(d-1))+(() if critical else (d,))
    for c in allowed:
        s=d-c
        E=cyclic_multigraph(t,s) if s else ()
        fixed=[list(range(c)) for i in range(t)]
        for j,(i,l) in enumerate(E,c):
            fixed[i].append(j)
            fixed[l].append(j)
        P=[k-len(S) for S in fixed]
        assert min(P)>=0
        top=c+len(E)+sum(P)
        slack=top-n
        floor=max(P) if not critical else 2
        if not 0<=slack<=sum(P)-floor:
            continue
        sizes=list(P)
        nextv=c+len(E)
        # Merge only corresponding private slots of different blocks.
        # Stop before a universal merged vertex in the critical setting.
        for j in range(max(sizes)):
            positions=[i for i in range(t) if sizes[i]>j]
            take=min(len(positions)-1,slack)
            group=positions[:take+1]
            for i in group:
                fixed[i].append(nextv)
            nextv+=1
            for i in positions[take+1:]:
                fixed[i].append(nextv)
                nextv+=1
            slack-=take
        panels=tuple(tuple(sorted(B)) for B in fixed)
        assert slack==0 and nextv==n and all(len(set(B))==k for B in panels)
        assert len(set(panels))==t
        assert not critical or len(set.intersection(*(set(B) for B in panels)))<r
        return panels,{"mode":"cyclic","core":c,"edges":E,"base_private":tuple(P),"unmerged_n":top}
    raise AssertionError("no allowed interval found")


def first_obstruction(n,r,panels):
    """First bad exact-r deletion: (deleted, live-components, active max panel size).
    Exact-r is sufficient since n-r>=3. Returns None for a valid panel.
    """
    if not 0 <= r <= n-3:
        raise ValueError("need n-r>=3")
    masks=[]
    nbr=[0]*n
    for B in panels:
        B=tuple(B)
        if len(set(B))!=len(B) or any(i<0 or i>=n for i in B):
            raise ValueError("malformed block")
        M=sum(1<<i for i in B)
        masks.append(M)
        for i in B:
            nbr[i]|=M
    full=(1<<n)-1
    for D in combinations(range(n),r):
        live=full^sum(1<<i for i in D)
        a=max(((M&live).bit_count() for M in masks),default=0)
        seen=0
        comps=[]
        while seen!=live:
            frontier=(seen^live)&-(seen^live)
            comp=0
            while frontier:
                comp |= frontier
                seen |= frontier
                q=0
                while frontier:
                    bit=frontier&-frontier
                    q|=nbr[bit.bit_length()-1]
                    frontier^=bit
                frontier=q&live&~seen
            comps.append(tuple(i for i in range(n) if (comp>>i)&1))
        if len(comps)!=1 or a<3:
            return D,tuple(comps),a
    return None


def reduce_tables(n,panels):
    """Reduce exact panel tables to (means, pair central, triple central).
    Each input entry is a pair (block in its local bit order, table dictionary).
    Omitted configurations have mass zero. Overlap inconsistency at tracked
    moments (orders 1..3) raises; this is not a full marginal compatibility test.
    """
    V=set(range(n))
    R={}
    for B,T in panels:
        B=tuple(B)
        if len(set(B))!=len(B) or not set(B)<=V:
            raise ValueError("malformed block")
        T={tuple(x):F(v) for x,v in T.items()}
        if sum(T.values())!=1 or any(len(x)!=len(B) or any(v not in (0,1) for v in x) or z<0
                                for x,z in T.items()):
            raise ValueError("malformed probability table")
        for a in (1,2,3):
            for J in combinations(range(len(B)),a):
                key=tuple(sorted(B[i] for i in J))
                val=sum((v for s,v in T.items() if all(s[i] for i in J)),F(0))
                if key in R and R[key]!=val:
                    raise ValueError("inconsistent overlaps of measured moments")
                R[key]=val
    mu=tuple(R[(i,)] for i in range(n))
    C={}; K={}
    for S,v in R.items():
        if len(S)==2:
            i,j=S
            C[S]=v-mu[i]*mu[j]
        elif len(S)==3:
            i,j,k=S
            K[S]=v-mu[i]*R[j,k]-mu[j]*R[i,k]-mu[k]*R[i,j]+2*mu[i]*mu[j]*mu[k]
    return mu,C,K
