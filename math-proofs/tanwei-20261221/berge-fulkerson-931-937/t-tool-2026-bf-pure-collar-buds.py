
"""A472. Grow an actual cubic collar through pure, pair-labeled outside feet.

Cases: a single exterior vertex with three feet, or independent vertices each
with two feet. Input uses genuine body-vertex feet, not detached signatures.
No solver and no graph packages. An exact gluing oracle such as A471 is separate.
"""
from itertools import combinations

def absorb(n,E,feet,buds):
    """feet: {body vertex: whole-group index 0/1/2}, all feet at distinct sites.

    Each bud is an actual different outside vertex and has no edges to other
    buds. Tuple of 3 consumes a standalone external vertex. Tuple of 2
    reallocates its one remaining leg to its own new body vertex.
    Return new number of points, physical edge list with stubs, row masks.
    """
    if any(g not in (0,1,2) or not 0<=v<n for v,g in feet.items()):raise ValueError
    if any(not 0<=a<b<n for a,b in E):raise ValueError
    pins=tuple(v for B in buds for v in B)
    if len(set(pins))!=len(pins) or not set(pins)<=feet.keys():raise ValueError("distinct physical feet")
    F={v:g for v,g in feet.items() if v not in pins};I=list(E)
    for j,B in enumerate(buds):
        G={feet[v] for v in B}
        if len(B) not in (2,3) or len(B)!=len(G):raise ValueError("actual disjoint whole groups")
        I.extend((v,n+j) for v in B)
        if len(B)==2:F[n+j]=(set(range(3))-G).pop()
    new=n+len(buds);pins=tuple(sorted(F))
    I.extend((v,new+j) for j,v in enumerate(pins))
    P=tuple(sorted(sum(1<<j for j,v in enumerate(pins) if F[v]==g) for g in range(3) for i in range(2)))
    return new,tuple(I),P

def geometry_base(n,E):
    """For at most three independent additions, short cycles/cuts use this data."""
    A=[0]*n
    for u,v in E:A[u]|=1<<v;A[v]|=1<<u
    D=[0]*(1<<n);F=[]
    for s in range(1,1<<n):
        x=s&-s;j=x.bit_length()-1
        D[s]=D[s-x]+(s&A[j]).bit_count()
        k=s.bit_count()
        if k>=3 and 3*k-2*D[s]<=8:F.append((s,k,D[s]))
    return tuple(A),tuple(F)

def local_geometry(buds,A,D):
    """Return a literal forbidden cycle(3/4), or subset with <=5 outgoing edges.

    For the last return, the subset has >5 vertices; the application still
    needs the far shore to be large/cyclic and the stated minimal structure.
    Test the subset using all supplied buds. Test proper bud subsets separately.
    """
    n=len(A)
    if not 1<=len(buds)<=3 or (len(buds)>1 and any(len(k)!=2 for k in buds)):raise ValueError
    for i,B in enumerate(buds):
        for u,v in combinations(B,2):
            if A[u]>>v&1:return ('cycle',(u,v,n+i))
            W=A[u]&A[v]
            if W:return ('cycle',(u,(W&-W).bit_length()-1,v,n+i))
    P=sum(1<<v for B in buds for v in B)
    h=len(buds)
    for s,k,e in D:
        if k+h>5 and 3*(k+h)-2*(e+(s&P).bit_count())<=5:return ('cut',s)
