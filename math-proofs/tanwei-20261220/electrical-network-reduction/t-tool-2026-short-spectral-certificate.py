"""A269: finite spectral certificate for shorting connected interior groups.

Use positive rational conductances, int labels 0..n-1, edge tuples (u,v,w).
Local generalized eigenvalues are certified by exact rational inertia,
not by floating eigensolvers. Multiple-group default doubles intergroup leaks.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def _edges(n,edges):
    out=[]
    for u,v,a in edges:
        w=F(a)
        if u==v or not 0<=u<n or not 0<=v<n or w<=0:
            raise ValueError("invalid edge")
        out.append((u,v,w))
    return out


def _lap(n,edges):
    A=[[F(0)]*n for _ in range(n)]
    for i,j,w in edges:
        A[i][i]+=w
        A[j][j]+=w
        A[i][j]-=w
        A[j][i]-=w
    return A


def _solve(A,B):
    n=len(A)
    M=[list(x)+list(y) for x,y in zip(A,B)]
    for k in range(n):
        r=next((r for r in range(k,n) if M[r][k]),None)
        if r is None:
            raise ValueError("singular block")
        M[r],M[k]=M[k],M[r]
        a=M[k][k]
        M[k]=[x/a for x in M[k]]
        for i in range(n):
            if i!=k and M[i][k]:
                q=M[i][k]
                M[i]=[x-q*y for x,y in zip(M[i],M[k])]
    return [r[n:] for r in M]


def inertia(A):
    """Exact congruence inertia; returns (positive, zero, negative)."""
    M=[list(map(F,row)) for row in A]
    if any(len(row)!=len(M) for row in M) or any(M[i][j]!=M[j][i]
            for i in range(len(M)) for j in range(i)):
        raise ValueError("square symmetric matrix required")
    p=z=m=0
    while M:
        n=len(M)
        i=next((i for i in range(n) if M[i][i]),None)
        if i is not None:
            d=M[i][i]
            p+=d>0
            m+=d<0
            I=[j for j in range(n) if j!=i]
            M=[[M[j][k]-M[j][i]*M[i][k]/d for k in I] for j in I]
        else:
            pair=next(((i,j) for i in range(n) for j in range(i+1,n) if M[i][j]),None)
            if pair is None:
                z+=n
                break
            i,j=pair
            a=M[i][j]
            p+=1
            m+=1
            I=[v for v in range(n) if v not in pair]
            M=[[M[v][w]-(M[v][i]*M[j][w]+M[v][j]*M[i][w])/a for w in I] for v in I]
    return p,z,m


@dataclass(frozen=True)
class LocalSpectrum:
    grounded_lap: tuple
    grounded_variance: tuple
    leak: tuple
    resistance: tuple
    upper: F
    rank: int

    def count_above(self,threshold):
        t=F(threshold)
        return inertia([[t*a-b for a,b in zip(R,S)]
                        for R,S in zip(self.grounded_lap,self.grounded_variance)])[2]

    def bracket(self,index=1,rounds=35):
        if not isinstance(index,int) or not isinstance(rounds,int) or index<1 or rounds<0:
            raise ValueError("invalid rank or rounds")
        if index>self.rank:
            return F(0),F(0)
        lo,hi=F(0),self.upper
        for _ in range(rounds):
            mid=(lo+hi)/2
            if self.count_above(mid)>=index:
                lo=mid
            else:
                hi=mid
        return lo,hi


def local_spectrum(n,internal,leak):
    if not isinstance(n,int) or n<1:
        raise ValueError("n must be positive")
    h=tuple(map(F,leak))
    if len(h)!=n or min(h)<0:
        raise ValueError("invalid leak weights")
    L=_lap(n,_edges(n,internal))
    lump=tuple(tuple(L[i][j] for j in range(1,n)) for i in range(1,n))
    if inertia(lump)!=(n-1,0,0):
        raise ValueError("each declared cluster must be internally connected")
    H=sum(h)
    W=tuple(tuple((h[i] if i==j else F(0))-(h[i]*h[j]/H if H else 0)
                  for j in range(1,n)) for i in range(1,n))
    inv=_solve(lump,[[F(i==j) for j in range(n-1)] for i in range(n-1)])
    G=[[F(0)]*n]+[[F(0)]+row for row in inv]
    R=tuple(tuple(G[i][i]+G[j][j]-2*G[i][j] for j in range(n)) for i in range(n))
    U=[i for i,v in enumerate(h) if v]
    upper=H*max((R[i][j] for i in U for j in U),default=F(0))/4
    return LocalSpectrum(lump,W,h,R,upper,max(0,len(U)-1))


@dataclass(frozen=True)
class Certificate:
    groups: tuple
    spectra: tuple

    def count_above(self,threshold):
        return sum(a.count_above(threshold) for a in self.spectra)

    def factor_bracket(self,index=1,rounds=35):
        if not isinstance(index,int) or not isinstance(rounds,int) or index<1 or rounds<0:
            raise ValueError("invalid rank or rounds")
        if index>sum(s.rank for s in self.spectra):
            return F(1),F(1)
        lo,hi=F(0),max(s.upper for s in self.spectra)
        for _ in range(rounds):
            mid=(lo+hi)/2
            if self.count_above(mid)>=index:
                lo=mid
            else:
                hi=mid
        return 1+lo,1+hi


def _groups(n,B,groups):
    B=tuple(B)
    C=tuple(tuple(sorted(G)) for G in groups)
    members=[v for G in C for v in G]
    if (not B or len(set(B))!=len(B) or any(not isinstance(v,int) or not 0<=v<n for v in B+tuple(members))
        or any(not G for G in C) or len(set(members))!=len(members) or set(members)&set(B)):
        raise ValueError("invalid boundary or disjoint interior groups")
    return B,C


def spectral_certificate(n,edges,boundary,groups):
    B,C=_groups(n,boundary,groups)
    row={v:(i,j) for i,G in enumerate(C) for j,v in enumerate(G)}
    local=[[] for G in C]
    h=[[F(0)]*len(G) for G in C]
    for u,v,a in _edges(n,edges):
        r,s=row.get(u),row.get(v)
        if r is not None and s is not None and r[0]==s[0]:
            local[r[0]].append((r[1],s[1],a))
        else:
            fac=2 if r is not None and s is not None else 1
            for x in (r,s):
                if x is not None:
                    h[x[0]][x[1]]+=fac*a
    spectra=tuple(local_spectrum(len(G),E,l) for G,E,l in zip(C,local,h))
    return Certificate(C,spectra)


def response(n,edges,boundary):
    """Exact symmetric response matrix, every connected component must meet B."""
    B,C=_groups(n,boundary,())
    I=sorted(set(range(n))-set(B))
    L=_lap(n,_edges(n,edges))
    U=_solve([[L[i][j] for j in I] for i in I],[[L[i][b] for b in B] for i in I])
    return tuple(tuple(L[a][b]-sum(L[a][i]*U[k][l] for k,i in enumerate(I))
        for l,b in enumerate(B)) for a in B)


def short_response(n,edges,boundary,groups):
    B,C=_groups(n,boundary,groups)
    root={v:v for v in range(n)}
    for G in C:
        for v in G:
            root[v]=G[0]
    ids={v:i for i,v in enumerate(sorted(set(root.values())))}
    quotient=[(ids[root[u]],ids[root[v]],w) for u,v,w in _edges(n,edges) if root[u]!=root[v]]
    return response(len(ids),quotient,[ids[v] for v in B])


def sharp_pendant(n,edges,leak):
    """For one cluster, build a terminal per nonzero exit weight."""
    E=_edges(n,edges)
    leak=tuple(map(F,leak))
    local_spectrum(n,E,leak)
    B=[]
    for i,h in enumerate(leak):
        if h:
            b=n+len(B)
            B.append(b)
            E.append((i,b,h))
    if not B:
        raise ValueError("sharp exterior needs at least one exit")
    return n+len(B),tuple(E),tuple(B)
