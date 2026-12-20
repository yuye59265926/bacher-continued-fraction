"""Exact small directional mixed-mass certificates; Python 3 standard library.
The QR bound is returned as a square and uses the rational inscribed cube
(R/d), not the slightly larger (R/sqrt(d)) cube of the theorem.
"""
from fractions import Fraction as Q
from math import factorial
from itertools import combinations


def _dot(x,y):
    return sum((u*v for u,v in zip(x,y)),Q(0))


def orthogonal_residual_sq(rows, order=None):
    """Squared Gram-Schmidt residual lengths using rational arithmetic."""
    V=tuple(tuple(map(Q,row)) for row in rows)
    d=len(V)
    if not d or any(len(v)!=d for v in V):
        raise ValueError("need d rows in dimension d")
    O=tuple(range(d)) if order is None else tuple(order)
    if sorted(O)!=list(range(d)):
        raise ValueError("order is not a permutation")
    pairs=[]
    for i in O:
        w=V[i]
        for u,s in pairs:
            a=_dot(w,u)/s
            w=tuple(x-a*y for x,y in zip(w,u))
        s=_dot(w,w)
        if not s:
            return tuple(t for u,t in pairs)+(Q(0),)*(d-len(pairs))
        pairs.append((w,s))
    return tuple(s for u,s in pairs)


def directional_mass_bound_sq(rows, exponents, interval_constants, radius=1,order=None):
    """Square of certified lower bound; assumes each interval bound is valid
    on its required projection of the ball. Integer powers only.
    """
    V=tuple(tuple(row) for row in rows)
    p=tuple(exponents)
    c=tuple(map(Q,interval_constants))
    R=Q(radius)
    d=len(V)
    if not d or len(p)!=d or len(c)!=d or any(not isinstance(s,int) or s<2 for s in p):
        raise ValueError("need d integer powers >=2 and d constants")
    if R<=0 or any(a<=0 for a in c):
        raise ValueError("need positive radius and constants")
    O=tuple(sorted(range(d),key=lambda i:(-p[i],i))) if order is None else tuple(order)
    r=orthogonal_residual_sq(V,O)
    b=(2*R/d)**sum(s-1 for s in p)/factorial(d)
    for ci in c:
        b*=ci
    ans=b*b
    for i,ri in zip(O,r):
        ans*=ri**p[i]
    return dict(order=O,residual_sq=r,mass_lower_sq=ans,
                angular_power=sum(p)-max(p))


def window_kappa(dim,p):
    """Certificate constant valid on intervals of length <=2."""
    if dim<2 or not isinstance(p,int) or p<2:
        raise ValueError("need dim>=2, integer p>=2")
    return min(Q(1,(16*dim)**(p-2)),Q(1,48*dim*2**(p-2)))


def window_breaks(a,b,slot,dim,scale):
    """Cuts of slot i's phase-window histogram inside [a,b]."""
    a,b,e=map(Q,(a,b,scale))
    if not a<=b or e<=0 or not 0<=slot<dim:
        raise ValueError("bad interval, scale or slot")
    T=8*dim*e
    offset=8*slot*e
    ks=range((a-offset)//T-1,(b-offset)//T+2)
    return tuple(sorted({a,b}|{x for k in ks for x in (k*T+offset,k*T+offset+e) if a<x<b}))


def window_density(s,slot,dim,scale,p):
    """Step-bump proxy (C^1 convex primitive); endpoints do not affect mass."""
    s,e=Q(s),Q(scale)
    if e<=0 or not 0<=slot<dim or p<2:
        raise ValueError("bad slot, power, or scale")
    r=(s-8*slot*e)%(8*dim*e)
    return e**(p-2)+int(0<=r<e)


def window_mass(a,b,slot,dim,scale,p):
    cuts=window_breaks(a,b,slot,dim,scale)
    return sum(((v-u)*window_density((u+v)/2,slot,dim,scale,p)
                for u,v in zip(cuts,cuts[1:])),Q(0))


def _clip(poly,axis,v,below):
    if not poly:
        return ()
    res=[]
    X=poly[-1]
    for Y in poly:
        a=(X[axis]<=v) if below else (X[axis]>=v)
        b=(Y[axis]<=v) if below else (Y[axis]>=v)
        if a!=b:
            l=(v-X[axis])/(Y[axis]-X[axis])
            res.append(tuple(x+l*(y-x) for x,y in zip(X,Y)))
        if b:
            res.append(Y)
        X=Y
    return tuple(res)


def _area(poly):
    return abs(sum((x*z-y*w for (x,y),(w,z) in zip(poly,poly[1:]+poly[:1])),Q(0)))/2


def window_square_mass(rows, scale, powers, radius=1):
    """Exact 2D mixed mass on an x-square, by clipping to z histogram cells."""
    A,B=tuple(tuple(map(Q,row)) for row in rows)
    R=Q(radius)
    if len(A)!=2 or len(B)!=2 or len(powers)!=2 or R<=0:
        raise ValueError("need 2D square data")
    det=A[0]*B[1]-A[1]*B[0]
    if not det:
        return Q(0)
    P=tuple((_dot(A,x),_dot(B,x)) for x in ((-R,-R),(R,-R),(R,R),(-R,R)))
    X,Y=(window_breaks(min(z[i] for z in P),max(z[i] for z in P),i,2,scale)
         for i in range(2))
    total=Q(0)
    for a,b in zip(X,X[1:]):
        P0=_clip(_clip(P,0,a,False),0,b,True)
        if not P0:
            continue
        u=window_density((a+b)/2,0,2,scale,powers[0])
        for c,d in zip(Y,Y[1:]):
            P1=_clip(_clip(P0,1,c,False),1,d,True)
            if not P1:
                continue
            v=window_density((c+d)/2,1,2,scale,powers[1])
            total+=u*v*_area(P1)
    return abs(det)*total/2
