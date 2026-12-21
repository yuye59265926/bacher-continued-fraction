"""Depth-two equiradial tree: exact-weight Euclidean ball certificate.

Inputs describe a rooted tree whose leaf radius has been normalized to 1:
(t_i, n_i) = distance from child i to its n_i leaves; t_i=0 describes a
single direct root leaf. Positive t_i<1 can also have n_i=1 (unary child).
The certificate is exact over rational intervals in squared trial q,
and applies to the canonical equiradial Euclidean leaf realization.
"""
from fractions import Fraction as Q
from math import isqrt


def sqrt_bounds(x,bits):
    x=Q(x)
    if x<0 or type(bits) is not int or bits<1:raise ValueError("nonnegative radicand, positive bits")
    s=1<<bits;k=isqrt(x.numerator*s*s//x.denominator);u=Q(k,s)
    return u,(u if u*u==x else Q(k+1,s))


def sharp_cap(m,b,bits=80):
    """Return rigorous (squared sharp multiplier, worst uniform t, sqrt ratio)."""
    if type(m) is not int or type(b) is not int or m<2 or b<2:
        raise ValueError("need root and substar arities >=2")
    g=Q(1,m);D=1-g+Q(1,b);U=2-2*Q(1,b)
    l,u=sqrt_bounds(1-g*D,bits)
    zl,zu=D/(1+u),D/(1+l)
    return (U/(1-zl*zl),U/(1-zu*zu)),(1/(2-g*(1+zl)),1/(2-g*(1+zu))),(zl,zu)


def waterfill(v2,A):
    """Exactly maximize sum_i A_i*w_i-v_i^2*w_i^2 on the simplex."""
    v2,A=tuple(map(Q,v2)),tuple(map(Q,A));n=len(v2)
    if len(A)!=n or not n or min(v2)<=0:raise ValueError("orthogonal radii must be positive")
    J=sorted(range(n),key=lambda j:A[j],reverse=True)
    c=Q(-1);d=Q(0)
    for i,j in enumerate(J):
        c+=A[j]/(2*v2[j]);d+=1/(2*v2[j]);mu=c/d
        if i+1==n or A[J[i+1]]<=mu:break
    w=tuple(max(Q(0),(a-mu)/(2*v)) for v,a in zip(v2,A,strict=True))
    assert sum(w)==1
    z=sum(a*x-v*x*x for v,a,x in zip(v2,A,w,strict=True))
    norm2=sum(v*x*x for v,x in zip(v2,w,strict=True))
    distance2=tuple(v*(1-2*x)+norm2 for v,x in zip(v2,w,strict=True))
    assert z==max(d-v+a for d,v,a in zip(distance2,v2,A,strict=True))
    return z,w,distance2


def trial(groups,q,bits=80):
    """Decide yes/no/uncertain, with squared sphere violations or star failure."""
    G=tuple((Q(t),n) for t,n in groups);q=Q(q)
    if not G or q<0 or any(not 0<=t<1 or type(n) is not int or n<1 or (not t and n!=1)
                         for t,n in G):
        raise ValueError("positive-radius depth-two group data required")
    v2=[];lo=[];hi=[]
    for i,(t,n) in enumerate(G):
        U=2-2*Q(1,n)
        if t>0 and q<U:return {"status":"no","star":i}
        lo0,hi0=sqrt_bounds(q*(q-U),bits)
        core=q*(1-t)**2+(q-U)*t*t
        v2.append(2-U*t*t)
        lo.append(core+2*t*(1-t)*lo0);hi.append(core+2*t*(1-t)*hi0)
    L=waterfill(v2,[v-z for v,z in zip(v2,hi,strict=True)])
    H=waterfill(v2,[v-z for v,z in zip(v2,lo,strict=True)])
    status="yes" if H[0]<=0 else ("no" if L[0]>0 else "uncertain")
    if status=="yes":assert all(d<=s for d,s in zip(H[2],lo,strict=True))
    return {"status":status,"power":(L[0],H[0]),"root_weights":H[1],
            "distance_sq":H[2],"dual_weights":L[1]}


def bracket(groups,width=Q(1,1<<30)):
    """Certified interval for the squared optimum of these real leaf groups."""
    G=tuple(groups);w=Q(width)
    if w<=0:raise ValueError("positive interval width")
    l,u=Q(0),Q(8,3)
    if len(G)==1 and G[0][1]==1:return Q(0),Q(0)
    while u-l>w:
        bits=40;got=[]
        while not got:
            for q in ((2*l+u)/3,(l+2*u)/3):
                z=trial(G,q,bits)["status"]
                if z!="uncertain":got.append((q,z))
            bits*=2
        for q,z in got:
            if z=="yes":u=min(u,q)
            else:l=max(l,q)
    return l,u
