"""Sharp equal-depth tree extension: Hilbert-kernel distance and dual certificate.

This is a standard-library interval verifier, not a CAT(0) optimizer.
Heights are nonnegative remaining distances to the marked leaf sphere.
Given literal positive rational lengths from the leaves back to the root,
profile() encloses the norm of a specific feasible Hilbert extension and
validates a dual lower certificate on a complete regular weighted tree.
For an arbitrary equidistant tree, kernel_sq() gives distances of the
explicit intermediate Hilbert points from heights of vertices and LCA.
"""
from fractions import Fraction as Q
from math import isqrt


def sqrt_interval(x, bits=80):
    x=Q(x)
    if x<0 or type(bits) is not int or bits<1:raise ValueError("sqrt interval input")
    s=1<<bits
    k=isqrt(x.numerator*s*s//x.denominator)
    a=Q(k,s)
    return a,(a if a*a==x else Q(k+1,s))


def _unit_log(x, n):
    z=(x-1)/(x+1);z2=z*z
    y=z;s=Q(0)
    for j in range(n):
        s+=2*y/(2*j+1);y*=z2
    return s,s+2*y/((2*n+1)*(1-z2))


def log_interval(x, n=32):
    x=Q(x)
    if x<=0 or type(n) is not int or n<1:raise ValueError("log interval input")
    if x==1:return Q(0),Q(0)
    if x<1:
        a,b=log_interval(1/x,n)
        return -b,-a
    shift=max(0,x.numerator.bit_length()-x.denominator.bit_length()-1)
    z=x/(1<<shift)
    while z>=2:z/=2;shift+=1
    a,b=_unit_log(z,n);c,d=_unit_log(Q(2),n)
    return a+shift*c,b+shift*d


def _arm(x,m,n):
    if x==m:return Q(0),Q(0)
    if x==0:return 2*m*m,2*m*m
    a,b=log_interval(m/x,n);base=2*(m*m-x**4/(m*m))
    return max(Q(0),base-8*x*x*b),base-8*x*x*a


def kernel_sq(root_height, lca_height, x_height, y_height, n=32):
    """Squared distance enclosure for the kernel at two arbitrary vertices."""
    H,m,x,y=map(Q,(root_height,lca_height,x_height,y_height))
    if not 0<=x<=m<=H or not 0<=y<=m:
        raise ValueError("inconsistent heights")
    if m==0:return Q(0),Q(0)
    a,b=_arm(x,m,n);c,d=_arm(y,m,n)
    shared=2*(x*x-y*y)**2*(1/(m*m)-1/(H*H))
    # A smooth path may turn at LCA; its length still bounds the norm.
    universal=8*(2*m-x-y)**2
    return a+c+shared,min(b+d+shared,universal)


def leaf_amplitudes_squared(b, lengths):
    """Regular b-ary tree; lengths indexed from leaves toward the root."""
    if type(b) is not int or b<2:raise ValueError("branching >=2 required")
    L=tuple(map(Q,lengths))
    if not L or any(x<=0 for x in L):raise ValueError("positive lengths")
    ans=[];s=Q(0);r=Q(0)
    for a in L:
        s+=a
        q=(2*s*s-r)*Q(b-1,b)
        assert q>0
        ans.append(q);r+=q
    return tuple(ans)


def profile(b, lengths, dual_squared=None, bits=80, n=32):
    """Certified specific dual and explicit kernel bounds for the true norm.

    dual_squared=optional nonnegative rational squares w_k^2. The default
    telescopes on unit-length complete trees, but is just a trial dual on
    other length schedules. Return attained kernel norm squared interval,
    a lower-certificate ratio interval, and individual energy data.
    """
    L=tuple(map(Q,lengths));R=leaf_amplitudes_squared(b,L)
    h=len(L)
    W=tuple(Q(1,k*k)-Q(1,(k+1)**2) for k in range(1,h+1)) if dual_squared is None else tuple(map(Q,dual_squared))
    if len(W)!=h or min(W)<0 or not any(W):raise ValueError("nonzero nonnegative dual")
    ll=Q(0);lu=Q(0)
    for r,w in zip(R,W,strict=True):
        a,b0=sqrt_interval(r*w,bits);ll+=a;lu+=b0
    dl=Q(0);du=Q(0);z=Q(0)
    for a,w in zip(reversed(L),reversed(W),strict=True):
        z+=w;v,u=sqrt_interval(z,bits);dl+=a*v;du+=a*u
    if dl<=0:raise ValueError("increase bits to separate the denominator from zero")
    B=[];H=sum(L);x=Q(0)
    for a in L:
        y=x+a
        e,f=kernel_sq(H,y,x,y,n)
        B.append((e/(a*a),f/(a*a)))
        x=y
    P=max(e for e,f in B),max(f for e,f in B)
    return {"lower_ratio":(ll/du,lu/dl),"kernel_norm_sq":P,"amplitudes_sq":R,
            "row_energy_sq":tuple(B)}
