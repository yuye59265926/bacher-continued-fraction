"""A342: exact parity and forest-inertia tests for weighted odd strands.

Joint tables use exact uniform marginals. Odd strand lengths and positive
rational terminal weights summing to one determine the full table.
A 2m+1 support connected square table always admits this representation.
No support-budget spectral optimization algorithm is claimed.
"""
from fractions import Fraction as Q


def f(x):
    if not isinstance(x,(int,str,Q)):
        raise TypeError("use exact rational values")
    return Q(x)


def params(lengths,weights):
    L=tuple(lengths)
    A=tuple(map(f,weights))
    if (len(L)<2 or len(L)!=len(A)
            or any(not isinstance(l,int) or l<1 or l%2==0 for l in L)
            or L.count(1)>1 or min(A)<=0 or sum(A)!=1):
        raise ValueError("odd lengths and positive weights required; at most one direct edge")
    return L,A


def table(lengths,weights):
    L,A=params(lengths,weights)
    m=1+sum((l-1)//2 for l in L)
    P=[[Q(0)]*m for _ in range(m)]
    j=1
    for l,a in zip(L,A,strict=True):
        u=0
        for _ in range((l-1)//2):
            P[u][j]=a/m
            P[j][j]=(1-a)/m
            u=j
            j+=1
        P[u][0]=a/m
    return tuple(map(tuple,P))


def extract_three(P):
    """Recover (odd lengths, weights) from a connected uniform 2m+1 table."""
    P=tuple(tuple(map(f,row)) for row in P)
    m=len(P)
    if (m<2 or any(len(row)!=m or any(x<0 for x in row) or sum(row)!=Q(1,m) for row in P)
            or any(sum(col)!=Q(1,m) for col in zip(*P))):
        raise ValueError("uniform square joint table required")
    G=[{} for _ in range(2*m)]
    for i in range(m):
        for j,w in enumerate(P[i]):
            if w:
                G[i][m+j]=G[m+j][i]=m*w
    B=tuple(i for i in range(2*m) if len(G[i])!=2)
    if (len(B)!=2 or B[0]>=m or B[1]<m or any(len(G[x])!=3 for x in B)):
        raise ValueError("not connected support with exactly 2m+1 cells")
    x,y=B
    lengths=[]
    weights=[]
    seen={x,y}
    for s,val in sorted(G[x].items()):
        n=1
        u,v=x,s
        while v!=y:
            if v in seen:
                raise ValueError("not a three-strand support")
            seen.add(v)
            (w,)=set(G[v])-{u}
            u,v=v,w
            n+=1
        lengths.append(n)
        weights.append(val)
    if len(seen)!=2*m:
        raise ValueError("disconnected support")
    return params(lengths,weights)


def parity_blocks(lengths,weights,odd):
    """Return exact diagonal and edges of the reflected half-tree matrix."""
    L,A=params(lengths,weights)
    D=[Q(0)]
    E={}
    for l,a in zip(L,A,strict=True):
        u=0
        s=(l-1)//2
        for j in range(1,s+1):
            w=a if j%2 else 1-a
            v=len(D)
            D[u]+=w
            D.append(w)
            E[u,v]=-w
            u=v
        if odd:
            mid=a if (s+1)%2 else 1-a
            D[u]+=2*mid
    return tuple(D),E


def forest_inertia(diagonal,edges):
    """Exact (negative, zero, positive) inertia of a symmetric forest matrix.

    Nonzero offdiagonal entries are given once per unordered edge. Graph
    must be a forest. A zero leaf pivot can be removed with its parent
    as a 2x2 indefinite block, with no Schur changes on remaining nodes.
    """
    D=list(map(f,diagonal))
    n=len(D)
    G=[{} for _ in D]
    for (x,y),w in edges.items():
        w=f(w)
        if not 0<=x<n or not 0<=y<n or x==y or y in G[x] or not w:
            raise ValueError("invalid graph edge")
        G[x][y]=G[y][x]=w
    work=[i for i in range(n) if len(G[i])<=1]
    live=set(range(n))
    a=b=c=0
    while work:
        x=work.pop()
        if x not in live or len(G[x])>1:
            continue
        d=D[x]
        live.remove(x)
        if not G[x]:
            if d<0:
                a+=1
            elif d==0:
                b+=1
            else:
                c+=1
            continue
        (y,w),=G[x].items()
        del G[y][x]
        G[x].clear()
        if d:
            if d<0:
                a+=1
            else:
                c+=1
            D[y]-=w*w/d
            if len(G[y])<=1:
                work.append(y)
        else:
            live.remove(y)
            a+=1
            c+=1
            for z in tuple(G[y]):
                del G[z][y]
                if len(G[z])<=1:
                    work.append(z)
            G[y].clear()
    if live:
        raise ValueError("support graph contains a cycle")
    return a,b,c


def gap_bracket(lengths,weights,bits=32):
    """Exact dyadic enclosure for g=1-sigma_2^2, using two half-tree blocks."""
    if not isinstance(bits,int) or bits<1:
        raise ValueError("bits must be positive")
    ev,FE=parity_blocks(lengths,weights,False)
    od,FO=parity_blocks(lengths,weights,True)
    lo,hi=Q(0),Q(1)
    for _ in range(bits):
        mid=(lo+hi)/2
        e=forest_inertia(tuple(x-mid for x in ev),FE)[0]
        o=forest_inertia(tuple(x-mid for x in od),FO)[0]
        if e<=1 and o==0:
            lo=mid
        else:
            hi=mid
    return lo*(2-lo),hi*(2-hi)
