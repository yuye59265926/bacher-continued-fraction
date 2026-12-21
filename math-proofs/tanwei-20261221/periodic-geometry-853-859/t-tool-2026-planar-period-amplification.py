"""A377: a robust quadratic-period example for the planar optional-leaf chain."""
from fractions import Fraction as F


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def sub(a,b):
    return a[0]-b[0],a[1]-b[1]


def mul(c,a):
    return c*a[0],c*a[1]


def sq(a):
    return a[0]**2+a[1]**2


def polygon(q):
    """8q distinct vertices; unit square-lattice steps, each turn orthogonal."""
    if q<2:
        raise ValueError("q must be >= 2")
    out=[]; z=(0,0)
    E,N,W,S=(1,0),(0,1),(-1,0),(0,-1)
    for u,v in ((E,N),(W,N),(W,S),(E,S)):
        for _ in range(q):
            out.append(z); z=add(z,u)
            out.append(z); z=add(z,v)
    assert z==(0,0) and len(set(out))==len(out)
    return tuple(out)


def instance(q, drift=(0,0), perturb=None):
    """Optional radius window is [1-1/(100m), 1+1/(10m)]."""
    P=polygon(q); p=len(P); m=4*q+1; L=F(m)+F(6,5)
    v=tuple(map(F,drift))
    eta=tuple(tuple(map(F,z)) for z in perturb) if perturb is not None else ((F(0),F(0)),)*p
    if (len(v)!=2 or sq(v)>F(1,200*m)**2 or len(eta)!=p
            or any(len(x)!=2 or sq(x)>F(1,100)**2 for x in eta)):
        raise ValueError("drift or phase perturbations outside certified window")
    C=tuple(add(mul(L,P[(m*i)%p]),eta[i]) for i in range(p))
    U=[]
    for j,x in enumerate(P):
        a,b=sub(P[(j-1)%p],x),sub(P[(j+1)%p],x)
        assert sq(a)==sq(b)==1 and sq(sub(a,b))==2
        U.append(add(mul(L,x),mul(F(2,3),add(a,b))))
    return dict(p=p,m=m,L=L,v=v,C=C,U=tuple(U),period=p*m,
                r_lo=1-F(1,100*m),r_hi=1+F(1,10*m))


def parent(data,i,residue=0):
    """Absolute parent point. Keep i congruent to residue mod m."""
    m,p,v,U=(data[k] for k in ("m","p","v","U"))
    j=i-(i-residue)%m
    a=U[(m*j)%p]; b=U[(m*(j+m))%p]
    return add(mul(i,v),add(a,mul(F(i-j,m),sub(b,a))))


def leaf(data,i):
    return add(mul(i,data["v"]),data["C"][i%data["p"]])


def anchored(data,copies=1):
    """Exact optimal finite witness N=copies*p*m, anchored to given endpoints."""
    if copies<1:
        raise ValueError("need at least one whole large period")
    N=copies*data["period"]; m=data["m"]
    parents=tuple(parent(data,i,1) for i in range(N+1))
    retained=tuple(range(1,N,m))
    return parents,retained


def witness_checks(data,copies=1):
    """Actual edge inequalities (at smaller radius) and finite count."""
    X,keep=anchored(data,copies)
    lo=data["r_lo"]; m=data["m"]
    assert len(keep)==(len(X)-1)//m
    assert all(sq(sub(a,b))<=lo*lo for a,b in zip(X,X[1:]))
    assert all(sq(sub(X[i],leaf(data,i)))<=lo*lo for i in keep)
    return max(sq(sub(a,b)) for a,b in zip(X,X[1:]))


def hard_core_checks(data):
    """Finite table for the exclusion of positive time gaps less than m."""
    p,m,v,C,hi=(data[k] for k in ("p","m","v","C","r_hi"))
    assert all(sq(sub(a,b))>(2*hi)**2
               for i,a in enumerate(C) for b in C[i+1:])
    assert all(sq(sub(add(mul(k,v),C[(i+k)%p]),C[i]))>((k+2)*hi)**2
               for i in range(p) for k in range(1,m))
    return p*(m-1)


def distinct_example(q):
    """All actual leaf centers at different integer times are distinct."""
    p,m=8*q,4*q+1
    return instance(q,(F(1,200*m),F(0)),[(F(0),F(i,100*p)) for i in range(p)])
