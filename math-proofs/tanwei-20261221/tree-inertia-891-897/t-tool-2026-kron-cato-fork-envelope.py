"""A417 (#894): rational Kron traces and exact two-hub fork caps.
Kron operations use conductances, CAP input is squared distance.
Fork source has four unit spokes and a positive middle length (default one).
"""
from fractions import Fraction as F
from itertools import combinations

def _cap(C,n):
    C=tuple(tuple(map(F,r)) for r in C)
    if len(C)!=n or any(len(r)!=n for r in C):raise ValueError("square cap required")
    if any(C[i][i]!=0 or any(C[i][j]<0 or C[i][j]!=C[j][i] for j in range(i)) for i in range(n)):
        raise ValueError("symmetric nonnegative hollow cap required")
    return C

def kron(n,edges,keep,order=None):
    """Dense exact reweighting of (u,v,conductance) edges; parallel edges add."""
    keep=set(keep)
    if not keep or not keep.issubset(range(n)):raise ValueError("nonempty retained set")
    drop=sorted(set(range(n))-keep) if order is None else list(order)
    if len(set(drop))!=len(drop) or set(drop)!=set(range(n))-keep:raise ValueError("order mismatch")
    A=[[F(0) for _ in range(n)] for _ in range(n)]
    for i,j,w in edges:
        w=F(w)
        if not 0<=i<n or not 0<=j<n or i==j or w<0:raise ValueError("invalid edge")
        A[i][j]+=w;A[j][i]+=w
    alive=set(range(n))
    for v in drop:
        alive.remove(v)
        N=sorted(i for i in alive if A[v][i]>0)
        d=sum(A[v][i] for i in N)
        if d:
            for i,j in combinations(N,2):
                inc=A[v][i]*A[v][j]/d
                A[i][j]+=inc;A[j][i]+=inc
    return tuple((i,j,A[i][j]) for i,j in combinations(sorted(keep),2) if A[i][j])

def trace(n,edges,keep,C):
    C=_cap(C,n)
    return sum(w*C[i][j] for i,j,w in kron(n,edges,keep))

def star_defect(weights,C,z):
    """Fixed eliminated-star energy saving versus trace with caps.
    weights are actual conductances, not normalized. Uses zero-sum witness z.
    """
    w=tuple(map(F,weights));z=tuple(map(F,z));C=_cap(C,len(w))
    if not w or len(w)!=len(z) or min(w)<=0 or sum(z)!=0:raise ValueError("bad weights/witness")
    S=sum(w);a=max(abs(x)*S/y for x,y in zip(z,w))
    if not a:return F(0)
    value=sum(z[i]*z[j]*C[i][j] for i in range(len(z)) for j in range(len(z)))
    return S*max(F(0),value)/(6*a*a)

def trace_with_witness(n,edges,terminals,C,v,z):
    """Correct a single known free vertex's local gap after other elimination.
    Witness z is indexed by the retained terminal neighbors with positive rate.
    """
    terminals=set(terminals);edges=tuple(edges)
    if v in terminals or not 0<=v<n:raise ValueError("v must be a free vertex")
    C=_cap(C,n)
    L=kron(n,edges,terminals|{v})
    g={j if i==v else i:w for i,j,w in L if v in (i,j)}
    I=tuple(sorted(g))
    W=trace(n,edges,terminals,C)
    if not I:
        if z:raise ValueError("nonempty witness for no terminal neighbors")
        return W,F(0),I
    defect=star_defect([g[i] for i in I],[[C[i][j] for j in I] for i in I],z)
    return W,defect,I

def _data(low,high):
    S,H=F(low),F(high);delta=H-4-S
    if S<0 or delta<0 or delta*delta>16*S:
        raise ValueError("need 0<= H-4-S <=4 sqrt(S)")
    return S,H,delta/4

def euclidean_tables(low,high):
    """Two eligible Euclidean tables covering the CAT(0) cap polytope from above."""
    S,H,d=_data(low,high)
    J=8+2*S-H
    return tuple(tuple(tuple(F(x) for x in r) for r in
                 ((0,4,D,S),(4,0,S,E),(D,S,0,4),(S,E,4,0)))
                 for D,E in ((H,J),(J,H)))

def covering_mix(low,high,C):
    """Returns rational t for a pointwise dominating Euclidean blend, or None."""
    S,H,d=_data(low,high);C=_cap(C,4)
    A,B=euclidean_tables(S,H);L,U=F(0),F(1)
    for i,j in combinations(range(4),2):
        r=A[i][j]-B[i][j];y=C[i][j]-B[i][j]
        if r>0:L=max(L,y/r)
        elif r<0:U=min(U,y/r)
        elif y>0:return None
    return (L+U)/2 if L<=U else None

def fork_feasible(low,high,q,middle=1):
    """Exact rational threshold: is true universal squared factor <= q?"""
    S,H,d=_data(low,high);q,L=F(q),F(middle)
    if L<=0:raise ValueError("positive middle length required")
    if q<1:return False
    if S<=L*L:return True
    if d>=L:return q>=H/(L+2)**2
    X,Y,Z=q*L*L-d*d,4*(q-1),S-d*d
    W=Z-X-Y
    return W<=0 or 4*X*Y>=W*W

def fork_bracket(low,high,steps=50,middle=1):
    S,H,d=_data(low,high);L=F(middle)
    if L<=0:raise ValueError("positive middle length required")
    if S<=L*L:return F(1),F(1)
    if d>=L:return H/(L+2)**2,H/(L+2)**2
    lo,hi=F(1),max(F(2),S/(L*L))
    for _ in range(steps):
        q=(lo+hi)/2
        if fork_feasible(S,H,q,L):hi=q
        else:lo=q
    return lo,hi
