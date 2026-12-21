"""Suffix-ball recurrence and certified complete layered-tree extension.

Standard library only. A generic certificate accepts rational individual
row radii and squares of demanded scalar column sums. For a tree, radii
are normalized by lambda and target amplitudes by lambda^2. A reported
infeasible index is the first negative radicand proved by the interval
trace, not necessarily the earliest one if preceding comparisons tied.
"""
from fractions import Fraction as Q
from math import isqrt


def sqrt_interval(x,bits):
    s=1<<bits;k=isqrt(x.numerator*s*s//x.denominator)
    a=Q(k,s)
    return a,(a if a*a==x else Q(k+1,s))


def certificate(radii, demand_squared, bits=128):
    """Status "yes", "no", or "uncertain"; return all residual enclosures."""
    A=tuple(map(Q,radii));D=tuple(map(Q,demand_squared))
    if len(A)!=len(D) or any(x<0 for x in A+D) or type(bits) is not int or bits<1:
        raise ValueError("matched nonnegative rows/squared demands, positive bits")
    lo=hi=Q(0);trace=[];uncertain=False
    for a,z in zip(A,D,strict=True):
        x,y=(lo+a)**2-z,(hi+a)**2-z
        if y<0:
            trace.append((x,y,None,None));return "no",tuple(trace)
        uncertain |= x<0
        lo,hi=sqrt_interval(max(Q(0),x),bits)[0],sqrt_interval(y,bits)[1]
        trace.append((x,y,lo,hi))
    return ("uncertain" if uncertain else "yes"),tuple(trace)


def tree_amplitudes(lengths, branching):
    A=tuple(map(Q,lengths))
    B=(branching,)*len(A) if type(branching) is int else tuple(branching)
    if not A or min(A)<=0 or len(B)!=len(A) or any(type(b) is not int or b<1 for b in B):
        raise ValueError("positive tree lengths and integer layer branching")
    s=R=Q(0);out=[]
    for a,b in zip(A,B,strict=True):
        s+=a
        z=Q(b-1,b)*(2*s*s-R)
        assert z>=0
        R+=z;out.append(z)
    return A,tuple(out)


def tree_certificate(lengths, branching, lambda_squared, bits=128):
    A,D=tree_amplitudes(lengths,branching);q=Q(lambda_squared)
    if q<0:raise ValueError("negative squared multiplier")
    if not q:return ("no" if any(D) else "yes"),()
    return certificate(A,[z/q for z in D],bits)


def bracket(lengths,branching,width=Q(1,1<<34)):
    """Enclose the exact optimum squared by two provable trials."""
    A,D=tree_amplitudes(lengths,branching);w=Q(width)
    if w<=0:raise ValueError("positive requested interval width")
    if not any(D):return Q(0),Q(0)
    l,u=Q(0),Q(8)
    # The upper endpoint is known feasible by the explicit kernel even at a tie.
    while u-l>w:
        hits=[]
        bits=32
        while not hits:
            for z in ((2*l+u)/3,(l+2*u)/3):
                status,_=certificate(A,[v/z for v in D],bits)
                if status!="uncertain":hits.append((z,status))
            bits*=2
        for z,status in hits:
            if status=="yes":u=min(u,z)
            else:l=max(l,z)
    return l,u


def geometric_limit_squared(b, rho):
    rho=Q(rho)
    if type(b) is not int or b<2 or rho<=1:raise ValueError("require b>=2 and rho>1")
    return 2*(b-1)*(rho+1)**2/(b*rho**2-1)


def reconstruct(radii, demand_squared, bits=128):
    """Provable rational enclosures for a complete triangular allocation.

    Returns each COLUMN of signed-nonnegative z_jk. A list entry (l,u)
    encloses one common exact allocation. This routine never treats an
    unresolved interval as feasible. Finite output is quadratic in H.
    """
    A=tuple(map(Q,radii));D=tuple(map(Q,demand_squared))
    C,trace=certificate(A,D,bits)
    if C!="yes":raise ValueError(f"trial is {C}")
    ret=[];pool=[]
    for k,(a,d) in enumerate(zip(A,D,strict=True)):
        pool.append((a,a))
        Tlo,Thi=(sum((q[i] for q in pool),Q(0)) for i in (0,1))
        rlo,rhi=sqrt_interval(d,bits)
        if not Thi:ret.append([(Q(0),Q(0))]*len(pool));continue
        if not Tlo and d:raise ValueError("increase precision to prove positive radius")
        if not d:
            ret.append([(Q(0),Q(0))]*len(pool));continue
        lo_ratio,hi_ratio=rlo/Thi,min(Q(1),rhi/Tlo)
        ret.append([(p*lo_ratio,q*hi_ratio) for p,q in pool])
        down,up=sqrt_interval(1-hi_ratio**2,bits)[0],sqrt_interval(1-lo_ratio**2,bits)[1]
        pool=[(p*down,q*up) for p,q in pool]
    return ret


def stretch_barrier(lengths,b,rho):
    """Exact per-layer slack for cap B(b,rho)^2 on ratios >=rho."""
    rho=Q(rho);u=geometric_limit_squared(b,rho)
    A,D=tree_amplitudes(lengths,b)
    if any(y<rho*x for x,y in zip(A,A[1:])):
        raise ValueError("ratios below rho")
    y=h=Q(0);out=[]
    for a,r2 in zip(A,D,strict=True):
        h+=a;x=h/(rho+1)
        out.append(u*((y+a)**2-x*x)-r2)
        y=x
    return tuple(out)


def geometric_barrier(b,rho,height):
    rho=Q(rho);geometric_limit_squared(b,rho)
    if type(height) is not int or height<1:raise ValueError("positive integer height")
    return stretch_barrier([rho**k for k in range(height)],b,rho)
