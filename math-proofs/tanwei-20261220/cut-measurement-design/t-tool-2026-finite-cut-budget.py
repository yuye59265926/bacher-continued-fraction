"""A276. Finite-budget (equal-clock) raw cut designs from real sign bases.

All complete-graph edges are coordinates, with cuts unnormalized. Repeats
allowed. Masks have label 0 positive; default omits the unique empty cut.
The Plotkin upper bound is general (n>=4), the exact construction n=4^m.
"""
from fractions import Fraction as F


def plotkin_cap(n,N):
    """Upper bound on the empirical Gram's least eigenvalue."""
    if n<4 or N<1:
        raise ValueError("require n>=4, N>=1")
    K=1+n*(n-1)//2
    d=N*(K*K//4)//(K*(K-1)//2)
    return F(d,2*N)


def _mod(v,f):
    d=f.bit_length()-1
    while v and v.bit_length()-1>=d:
        v^=f<<(v.bit_length()-1-d)
    return v


def _gcd(a,b):
    while b:
        a,b=b,_mod(a,b)
    return a


def _mul(a,b,f):
    y=0
    while b:
        if b&1:
            y^=a
        a<<=1
        b>>=1
    return _mod(y,f)


def _irreducible(e):
    for f in range((1<<e)|1,1<<(e+1),2):
        x=_mod(2,f)
        z=x
        for j in range(1,e+1):
            z=_mul(z,z,f)
            if 2*j<=e and _gcd(z^x,f)!=1:
                break
        else:
            if z==x:
                return f
    raise AssertionError("no irreducible polynomial found")


def _trace(a,e,f):
    z=0
    for j in range(e):
        z^=a
        a=_mul(a,a,f)
    assert z in (0,1)
    return z


def _dimension(n):
    if n<4 or n&(n-1) or (n.bit_length()-1)%2:
        raise ValueError("require n=4^m, m>=1")
    return n.bit_length()-1


def _polar_rows(t,d,f):
    """Upper triangular coefficients for the alternating form B_t."""
    e=d-1
    ts=[_mul(t,1<<i,f) for i in range(e)]
    p=[_trace(x,e,f) for x in ts]
    out=[0]*d
    for i in range(e):
        out[i]=p[i]<<e
        for j in range(i+1,e):
            a=_trace(_mul(ts[i],ts[j],f),e,f)^(p[i]&p[j])
            out[i]|=a<<j
    return tuple(out)


def _phase_mask(rows,n):
    mask=0
    for x in range(n):
        z=0
        for i,row in enumerate(rows):
            if x>>i&1:
                z^=(row&x).bit_count()&1
        mask|=z<<x
    return mask


def cut_masks(n,keep_empty=False):
    """Generate n^2/2 minus one equal-clock cuts, or include the empty cut.

    Iterate over templates and linear phases; output each cut as an integer
    bitmask. No randomized or approximate step.
    """
    d=_dimension(n)
    f=_irreducible(d-1)
    toggle=tuple(sum(1<<x for x in range(n) if x>>j&1) for j in range(d))
    for t in range(n//2):
        mask=_phase_mask(_polar_rows(t,d,f),n)
        if mask or keep_empty:
            yield mask
        for j in range(1,n):
            mask^=toggle[(j&-j).bit_length()-1]
            if mask or keep_empty:
                yield mask


def repeat_budget(n,reps=1,pad_one=False):
    """Return (run count, achieved lambda, Plotkin cap, reaches cap)."""
    _dimension(n)
    if not isinstance(reps,int) or reps<1:
        raise ValueError("require a positive repeat count")
    H=n*n//2
    N=reps*(H-1)+int(bool(pad_one))
    attained=F(reps*H,4*N)
    ub=plotkin_cap(n,N)
    return N,attained,ub,attained==ub


def repeat_masks(n,reps=1,pad_mask=None):
    """Repeat the schedule; optionally pad with any one nontrivial cut."""
    _dimension(n)
    if not isinstance(reps,int) or reps<1:
        raise ValueError("require a positive repeat count")
    ds=tuple(cut_masks(n))
    for j in range(reps):
        yield from ds
    if pad_mask is not None:
        if not isinstance(pad_mask,int) or not 0<pad_mask<(1<<n)-1:
            raise ValueError("require a nontrivial pad mask")
        yield pad_mask


def verify_even_moment(n,masks,target):
    """Verify all distinct degree 2,4 sign moments equal target exactly.

    This verifies scalar Gram (1-target)/4*(I+J); no claim of general
    optimality without a matched finite-budget bound.
    """
    from itertools import combinations
    a=tuple(masks)
    N=len(a)
    if not N or any(not isinstance(q,int) or q<0 or q>=1<<n for q in a):
        return False
    d=(1-F(target))*N/2
    if d.denominator!=1:
        return False
    cols=[sum((mask>>i&1)<<j for j,mask in enumerate(a)) for i in range(n)]
    for i,j in combinations(range(n),2):
        if (cols[i]^cols[j]).bit_count()!=d:
            return False
    for i,j,k,l in combinations(range(n),4):
        if (cols[i]^cols[j]^cols[k]^cols[l]).bit_count()!=d:
            return False
    return True


def restricted_masks(parent,n,keep_empty=False):
    """Restrict parent=4^m to its first n labels; repeats are allowed."""
    _dimension(parent)
    if not 4<=n<=parent:
        raise ValueError("require 4<=n<=parent")
    low=(1<<n)-1
    for x in cut_masks(parent,keep_empty=True):
        r=x&low
        if r or keep_empty:
            yield r


def restricted_budget(parent,n):
    """Return achieved (N,lambda,Plotkin cap,match) after deleting zero cuts."""
    N=sum(1 for _ in restricted_masks(parent,n))
    attained=F(parent*parent//2,4*N)
    ub=plotkin_cap(n,N)
    return N,attained,ub,attained==ub
