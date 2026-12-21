"""A327: fixed-degree dyadic Bernstein certificates, exact standard library.
Polynomial is a list of ordinary coefficients in ascending order.
Leaf tuples are (dyadic depth, dyadic index, exact Bernstein coefficients).
"""
from fractions import Fraction as F
from math import comb


def multiply(P,Q):
    R=[F(0)]*(len(P)+len(Q)-1)
    for i,c in enumerate(map(F,P)):
        for j,d in enumerate(map(F,Q)):
            R[i+j]+=c*d
    return tuple(R)


def power_root(a,m):
    a=F(a)
    if m<0:
        raise ValueError("m>=0")
    return tuple(F(comb(m,j))*(-a)**(m-j) for j in range(m+1))


def polynomial_from_roots(data):
    P=(F(1),)
    for a,m in data:
        P=multiply(P,power_root(a,m))
    return P


def interval_coefficients(P,D,L=0,R=1):
    """Computes degree-D Bernstein coefficients by affine shift, then exact conversion."""
    P=tuple(map(F,P))
    L,R=F(L),F(R)
    if not P or len(P)>D+1 or not L<R:
        raise ValueError("invalid degree or interval")
    h=R-L
    a=[sum((P[j]*comb(j,k)*L**(j-k)*h**k for j in range(k,len(P))),F(0))
       for k in range(len(P))]
    return tuple(sum((a[k]*F(comb(i,k),comb(D,k)) for k in range(min(i,len(P)-1)+1)),F(0))
                 for i in range(D+1))


def bisect_bernstein(B):
    """Both child coefficient arrays, exact midpoint de Casteljau."""
    q=list(map(F,B))
    if not q:
        raise ValueError("empty coefficient array")
    L=[q[0]]
    R=[q[-1]]
    while len(q)>1:
        q=[(a+b)/2 for a,b in zip(q,q[1:])]
        L.append(q[0])
        R.append(q[-1])
    return tuple(L),tuple(reversed(R))


def certify(P,D,epsilon=0,cap=4096):
    """Minimal-leaf midpoint tree, if found by cap.
    Returns (passed leaves, blocked intervals); blocked means no proof at cap.
    Does not assume the input polynomial is nonnegative.
    """
    eps=F(epsilon)
    B=interval_coefficients(P,D)
    if eps<0 or cap<0:
        raise ValueError("nonnegative epsilon and cap required")
    todo=[(0,0,tuple(c+eps for c in B))]
    passed=[]
    blocked=[]
    while todo:
        d,j,C=todo.pop()
        if min(C)>=0:
            passed.append((d,j,C))
        elif max(C)<0 or d==cap:
            # No refinement can certify a strictly negative polynomial.
            blocked.append((d,j,C))
        else:
            L,R=bisect_bernstein(C)
            todo.extend(((d+1,2*j+1,R),(d+1,2*j,L)))
    return tuple(passed),tuple(blocked)


def dyadic_dist(a,d):
    a=F(a)
    if d<0 or not 0<=a<=1:
        raise ValueError("invalid point or depth")
    z=a*2**d
    z-=z.numerator//z.denominator
    return min(z,1-z)


def pure_defect(a,m,d):
    """Exact min-negative magnitude on the leaf containing a for (x-a)^m at degree m."""
    if m<2 or m%2:
        raise ValueError("require positive even m")
    t=dyadic_dist(a,d)
    return t*(1-t)**(m-1)*F(1,2**(m*d))


def depth_proxy(a,m,epsilon,cap=4096):
    """First d with 2^-md * dist(2^d a,Z)<=epsilon; exact binary search."""
    if m<2 or m%2 or epsilon<=0 or cap<0:
        raise ValueError("positive epsilon, even multiplicity and nonnegative cap required")
    eps=F(epsilon)
    good=lambda d:dyadic_dist(a,d)*F(1,2**(m*d))<=eps
    if good(0):
        return 0
    if not good(cap):
        return None
    lo,hi=0,cap
    while hi-lo>1:
        md=(lo+hi)//2
        if good(md):
            hi=md
        else:
            lo=md
    return hi
