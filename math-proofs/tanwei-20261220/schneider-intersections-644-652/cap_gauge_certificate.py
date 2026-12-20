"""A167: exact dual-cap mixed-MA localization arithmetic.

The scalar data are trusted mathematical bounds; this program verifies
their arithmetic and optional planar/box geometry, not the convexity or
derivatives of a user-provided scalar profile. Python standard library.
"""
from fractions import Fraction as Q
from math import factorial, prod
from itertools import product


def cap_certificate(V, volume_w, weights, slopes, taus, inner_radius, eps):
    """Return a certified radius and a (possibly trivial) mass lower bound."""
    n=len(weights)
    V,volume_w,inner_radius,eps=map(Q,(V,volume_w,inner_radius,eps))
    w,a,t=[list(map(Q,x)) for x in (weights,slopes,taus)]
    if (n<1 or len(a)!=n or len(t)!=n or V<0 or volume_w<0
        or inner_radius<=0 or not 0<eps<1 or any(z<=0 for z in w+a)
        or any(z<0 for z in t)):
        raise ValueError("invalid cap scalars")
    radius=sum(x*y for x,y in zip(w,t))/(eps*inner_radius)
    loss=(1-(1-eps)**n)*volume_w/(factorial(n)*prod(w))
    lower=prod(a)*(V-loss)
    return {"radius":radius,"mass_lower":max(Q(0),lower),"raw_lower":lower,
            "normalized_tail_upper":loss}


def permanent(matrix):
    M=[list(map(Q,r)) for r in matrix]
    n=len(M)
    if any(len(r)!=n for r in M):
        raise ValueError("not square")
    dp=[Q(0)]*(1<<n)
    dp[0]=Q(1)
    for mask in range(1<<n):
        i=mask.bit_count()
        if i==n or not dp[mask]:
            continue
        for j in range(n):
            if not (mask>>j&1):
                dp[mask|(1<<j)]+=dp[mask]*M[i][j]
    return dp[-1]


def box_data(side_lengths,weights):
    """Axis-aligned boxes [0,a_ij], possibly lower-dimensional."""
    M=[list(map(Q,r)) for r in side_lengths]
    w=list(map(Q,weights))
    n=len(w)
    if not n or len(M)!=n or any(len(r)!=n for r in M):
        raise ValueError("need n n-boxes")
    if any(x<0 for r in M for x in r) or any(x<=0 for x in w):
        raise ValueError("negative length or nonpositive weight")
    width=[sum(w[i]*M[i][j] for i in range(n)) for j in range(n)]
    return {"mixed_volume":permanent(M)/factorial(n),
            "weighted_volume":prod(width),"inner_radius":min(width)/2}


def _cross(x,y,z):
    return (y[0]-x[0])*(z[1]-x[1])-(y[1]-x[1])*(z[0]-x[0])


def hull(points):
    P=sorted(set(tuple(map(Q,p)) for p in points))
    if not P or any(len(p)!=2 for p in P):
        raise ValueError("need nonempty planar points")
    if len(P)<=2:
        return P
    lo=[]
    hi=[]
    for order,chain in ((P,lo),(reversed(P),hi)):
        for p in order:
            while len(chain)>=2 and _cross(chain[-2],chain[-1],p)<=0:
                chain.pop()
            chain.append(p)
    return lo[:-1]+hi[:-1]


def area(P):
    if len(P)<3:
        return Q(0)
    return sum(u[0]*v[1]-u[1]*v[0] for u,v in zip(P,P[1:]+P[:1]))/2


def _edges(P):
    return zip(P,P[1:]+P[:1])


def _origin_in(P):
    o=(Q(0),Q(0))
    if len(P)==1:
        return P[0]==o
    if len(P)==2:
        return _cross(*P,o)==0 and all(a<=0<=b or b<=0<=a for a,b in zip(*P))
    return all(_cross(u,v,o)>=0 for u,v in _edges(P))


def _sum(P,R,w,v):
    return hull([(w*x+v*u,w*y+v*z) for (x,y),(u,z) in product(P,R)])


def polygon_data(polygons,weights,center,certified_radius):
    """Exact planar mixed volume and check of a proposed inscribed ball."""
    if len(polygons)!=2 or len(weights)!=2 or len(center)!=2:
        raise ValueError("need two polygons")
    P,R=map(hull,polygons)
    if not _origin_in(P) or not _origin_in(R):
        raise ValueError("a gauge polygon must contain the origin")
    w,v=map(Q,weights)
    c=tuple(map(Q,center))
    r=Q(certified_radius)
    if min(w,v,r)<=0:
        raise ValueError("positive weights and radius required")
    K=_sum(P,R,w,v)
    if len(K)<3:
        raise ValueError("weighted sum has no interior")
    for u,z in _edges(K):
        h=_cross(u,z,c)
        if h<0 or h*h < r*r*sum((a-b)**2 for a,b in zip(u,z)):
            raise ValueError("ball is not contained in weighted Minkowski sum")
    M=(area(_sum(P,R,1,1))-area(P)-area(R))/2
    return {"mixed_volume":M,"weighted_volume":area(K),"inner_radius":r}


if __name__=="__main__":
    P=[(0,0),(1,0),(0,1)]
    Qg=[(0,0),(2,0),(0,1)]
    z=polygon_data([P,Qg],[1,1],[Q(1,2)]*2,Q(1,2))
    assert z["mixed_volume"]==1
    print("A167 minimal example OK")

