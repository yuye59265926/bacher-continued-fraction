"""Finite-rational counterexamples to uniform max-sliced W_p inversion.

For each integer p>=1 and d>=2, bounded pth moments and all mixed moments
through p can coexist with fixed space W_p but vanishing max-sliced W_p.
The table routines expose a common proxy law on every rational direction.
No nonstandard dependencies.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import comb


def pack(items):
    m=defaultdict(F)
    for x,w in items:
        w=F(w)
        if w<0:
            raise ValueError("negative mass")
        if w:
            m[x]+=w
    if sum(m.values())!=1:
        raise ValueError("unit total mass required")
    return tuple(sorted(m.items()))


def dot(a,x):
    return sum(F(u)*v for u,v in zip(a,x))


def norm(x):
    return max(map(abs,x),default=F(0))


def project(points,row):
    return pack((dot(row,x),w) for x,w in points)


def wp_power(A,B,p):
    """Exact one-dimensional W_p^p via common ordered cumulative masses."""
    A=pack(A)
    B=pack(B)
    i=j=0
    l,r=A[0][1],B[0][1]
    ret=F(0)
    while i<len(A):
        u=min(l,r)
        ret+=u*abs(A[i][0]-B[j][0])**p
        l-=u;r-=u
        if not l:
            i+=1
            if i<len(A):
                l=A[i][1]
        if not r:
            j+=1
            if j<len(B):
                r=B[j][1]
    return ret


def radial_law(p,q,N):
    if not isinstance(p,int) or p<1 or F(q)<=1 or not isinstance(N,int) or N<1:
        raise ValueError("p,N positive integers, q>1 required")
    q=F(q)
    out=[]
    r=F(1)
    for _ in range(N):
        r*=q
        out.append((r,F(1,N)/r**p))
    out.append((F(0),1-sum(w for x,w in out)))
    return pack(out)


def angular_pair(p,d=2,degree=None):
    if not isinstance(p,int) or p<1 or not isinstance(d,int) or d<2:
        raise ValueError("need integer p>=1 and d>=2")
    degree=p if degree is None else degree
    if not isinstance(degree,int) or degree<p:
        raise ValueError("need integer degree>=p")
    V=[]
    W=[]
    for j in range(degree+2):
        x=(F(1),-1+F(2*j,degree+1))+(F(0),)*(d-2)
        z=tuple(-t for t in x)
        m=F(comb(degree+1,j),2**(degree+1))
        if p%2==0:
            dst=V if j%2==0 else W
            dst.extend(((x,m),(z,m)))
        else:
            V.append((x if j%2==0 else z,m))
            W.append((z if j%2==0 else x,m))
    return pack(V),pack(W)


def mix_rays(A,R):
    return pack((tuple(r*t for t in x),m*w) for x,m in A for r,w in R)


def signed_projection_moment(A,row,p):
    a=b=F(0)
    for x,w in A:
        t=dot(row,x)
        if t>=0:
            a+=w*t**p
        else:
            b+=w*(-t)**p
    return a,b


def common_proxy(A,R,row,p):
    """Mixture of positive/negative R plus an origin atom, for ||row||_1<=1."""
    row=tuple(map(F,row))
    if sum(map(abs,row))>1:
        raise ValueError("row must have l1 norm <=1")
    a,b=signed_projection_moment(A,row,p)
    return pack([(F(0),1-a-b)]+[(x,m*a) for x,m in R]+[(-x,m*b) for x,m in R])


def radial_power_bound(p,q,N):
    """Uniform upper bound on W_p^p(t R, Ber(t^p) R), 0<=t<=1."""
    q=F(q)
    if not isinstance(p,int) or p<1 or q<=1 or N<1:
        raise ValueError("need integer p>=1, q>1, N>=1")
    return 4**(p-1)*((1-1/q)**p+F(2,N)/(q**p-1)+1-q**(-p))


def certificate(p,n,d=2,*,q=None,levels=None,degree=None):
    """Return (angular pair, radial law, spatial lower, sliced upper^p).
    
    Default q=1+1/n and N=n^2. No huge point cloud is built unless mix_rays is used.
    """
    if not isinstance(n,int) or n<2:
        raise ValueError("need integer n>=2")
    q=1+F(1,n) if q is None else F(q)
    N=n*n if levels is None else levels
    degree=p if degree is None else degree
    V,W=angular_pair(p,d,degree)
    R=radial_law(p,q,N)
    return (V,W),R,F(1,degree+1),2**p*radial_power_bound(p,q,N)


def ray_distance_inf(x,v):
    """Exact distance from x to the closed nonnegative ray through v."""
    lines=[(F(s*a),-F(s*b)) for a,b in zip(x,v) for s in (-1,1)]
    r=[F(0)]
    for i,(a,b) in enumerate(lines):
        for c,d in lines[i+1:]:
            if b!=d:
                t=(c-a)/(b-d)
                if t>=0:
                    r.append(t)
    return min(max(a+b*t for a,b in lines) for t in r)


def first_moment_checksum(N):
    """Positive-quadrant model and its comonotone candidate, explicit p=1."""
    if not isinstance(N,int) or N<1:
        raise ValueError("need integer N>=1")
    z=((F(0),F(1,1<<N)),)+tuple((F(1<<j,N),F(1,1<<j)) for j in range(1,N+1))
    A=pack([((r,0),w/2) for r,w in z]+[((0,r),w/2) for r,w in z])
    B=pack([((r,r),w/2) for r,w in z]+[((0,0),F(1,2))])
    D=(1-F(1,1<<N))/N
    return A,B,D,F(1,2)+D


def _multi_indices(d,k):
    if d==1:
        yield (k,)
    else:
        for i in range(k+1):
            for rest in _multi_indices(d-1,k-i):
                yield (i,)+rest


def fixed_ray_power_balance(A,B,p):
    """Exact angular condition for equality of every signed p-part moment.
    
    A,B must be finite laws on the l_infinity unit sphere with common
    dimension. p must be a positive integer. No sampling of directions.
    """
    if not isinstance(p,int) or p<1:
        raise ValueError("p a positive integer required")
    a=pack((tuple(map(F,x)),w) for x,w in A)
    b=pack((tuple(map(F,x)),w) for x,w in B)
    d=len(a[0][0])
    if any(len(x)!=d or norm(x)!=1 for T in [a,b] for x,w in T):
        raise ValueError("need points on same l-infinity unit sphere")
    u=defaultdict(F)
    for sign,T in ((1,a),(-1,b)):
        for x,m in T:
            u[x]+=sign*m
    reps=[]
    for x in set(u):
        y=tuple(-t for t in x)
        if u.get(y,F(0))!=(-1)**p*u[x]:
            return False
        if x>y and u[x]:
            reps.append((x,u[x]))
        elif y not in u and u[x]:
            return False
    for I in _multi_indices(d,p):
        S=F(0)
        for x,w in reps:
            for u_i,k in zip(x,I):
                w*=u_i**k
            S+=w
        if S:
            return False
    return True
