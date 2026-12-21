"""A433: exact CAT(0) twin/box certificates for rational squared tables.

'yes' is used only with up to five twin representatives after all weighted
quartets. With more representatives, a negative quartet is decisive while
a pass is only 'unknown'. A box support witness is independently checkable.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import isqrt


def _square(A):
    n=len(A)
    if n==0 or any(len(row)!=n for row in A):
        raise ValueError("expected a nonempty square table")
    return [list(map(F,row)) for row in A]


def _dist2(A,positive=True):
    A=_square(A)
    n=len(A)
    if any(A[i][i]!=0 for i in range(n)):
        raise ValueError("nonzero diagonal")
    if any(A[i][j]!=A[j][i] or A[i][j]<0 or (positive and A[i][j]==0)
           for i,j in combinations(range(n),2)):
        raise ValueError("nonnegative symmetric true distance table required")
    return A


def twin_compression(D):
    """Return full twin classes, up to two representatives each, and subtable."""
    D=_dist2(D)
    n=len(D)
    used=set()
    groups=[]
    for i in range(n):
        if i in used:
            continue
        group=tuple(j for j in range(i,n) if j==i or (
            j not in used and all(D[i][k]==D[j][k] for k in range(n) if k not in (i,j))))
        groups.append(group)
        used.update(group)
    core=tuple(i for group in groups for i in group[:2])
    return groups,core,[[D[i][j] for j in core] for i in core]


def _triangle(D):
    for T in combinations(range(len(D)),3):
        x,y,z=sorted(D[i][j] for i,j in combinations(T,2))
        h=z-x-y
        if h>0 and h*h>4*x*y:
            return T
    return None


def quartet_min(D,i,k,j,l):
    """Exact min of Toyoda's weighted quadratic on the parameter square."""
    A,B=F(D[i][k]),F(D[j][l])
    C,U,V,W=map(F,(D[i][j],D[k][j],D[i][l],D[k][l]))
    P,Q,J=U-C-A,V-C-B,W+C-U-V
    candidates={(F(s),F(t)) for s in (0,1) for t in (0,1)}
    for t in (F(0),F(1)):
        if A:
            s=-(P+J*t)/(2*A)
            if 0<=s<=1:
                candidates.add((s,t))
    for s in (F(0),F(1)):
        if B:
            t=-(Q+J*s)/(2*B)
            if 0<=t<=1:
                candidates.add((s,t))
    det=4*A*B-J*J
    if det:
        s,t=(J*Q-2*B*P)/det,(J*P-2*A*Q)/det
        if 0<=s<=1 and 0<=t<=1:
            candidates.add((s,t))
    return min((A*s*s+B*t*t+J*s*t+P*s+Q*t+C,s,t) for s,t in candidates)


def _quad_pairs(n):
    E=list(combinations_with_replacement(range(n),2))
    for a,b in combinations_with_replacement(E,2):
        yield (*a,*b)


def classify(D):
    """Exact recognition on expanded metric tables whose twin core has <=5."""
    groups,idx,C=twin_compression(D)
    T=_triangle(C)
    if T is not None:
        return {"status":"no","core":idx,"triangle":tuple(idx[i] for i in T)}
    for i,k,j,l in _quad_pairs(len(idx)):
        val,s,t=quartet_min(C,i,k,j,l)
        if val<0:
            return {"status":"no","core":idx,"quad":(idx[i],idx[k],idx[j],idx[l]),
                    "s":s,"t":t,"slack":val}
    return {"status":"yes" if len(idx)<=5 else "unknown","core":idx,"groups":groups}


def quad_terms(i,k,j,l,s,t):
    """Linear coefficients of a weighted quadruple inequality."""
    s,t=F(s),F(t)
    if not 0<=s<=1 or not 0<=t<=1:
        raise ValueError("parameters outside [0,1]")
    return ((i,j,(1-s)*(1-t)),(k,j,s*(1-t)),(i,l,(1-s)*t),
            (k,l,s*t),(i,k,-s*(1-s)),(j,l,-t*(1-t)))


def box_upper(lower,upper,stress):
    """Strict negative upper is a CAT(0) no-solution certificate.

    Stress entries (i,k,j,l,s,t,weight); weights must be nonnegative.
    Lower,upper on squared distances. A nonnegative result is indecisive.
    """
    L,U=_dist2(lower,False),_dist2(upper,False)
    n=len(L)
    if len(U)!=n or any(L[i][j]>U[i][j] for i,j in combinations(range(n),2)):
        raise ValueError("incompatible bounds")
    C={}
    for i,k,j,l,s,t,w in stress:
        w=F(w)
        if w<0 or min(i,k,j,l)<0 or max(i,k,j,l)>=n:
            raise ValueError("nonnegative weights and valid labels required")
        for a,b,v in quad_terms(i,k,j,l,s,t):
            if a!=b:
                e=tuple(sorted((a,b)))
                C[e]=C.get(e,F(0))+w*v
    return sum(v*(U[i][j] if v>=0 else L[i][j]) for (i,j),v in C.items())


def sqrt_box(x,bits=55):
    x=F(x)
    if x<0 or bits<1:
        raise ValueError("nonnegative rational squared value and bits>0")
    p=x.numerator<<(2*bits);q=x.denominator
    a=isqrt(p//q)
    x=F(a,1<<bits)
    return (x,x) if a*a*q==p else (x,F(a+1,1<<bits))


def four_point_distortion_squared(ell,bits=55):
    """Enclose exact CAT(0) optimal squared distortion for Toyoda-type table."""
    ell=F(ell)
    if not 1<=ell<=4:
        raise ValueError("ell in [1,4]")
    a,b=sqrt_box(ell,bits)
    return max(F(1),ell/(1+b)),max(F(1),ell/(1+a))


def four_point_table(ell,rho=1):
    """Target Toyoda table at rho=1; analytic attaining candidate otherwise."""
    ell,rho=F(ell),F(rho)
    if not 1<=ell<=4 or rho<1:
        raise ValueError("ell in [1,4] and rho>=1")
    A=[[F(0)]*4 for _ in range(4)]
    for i,j in combinations(range(4),2):
        A[i][j]=A[j][i]=(rho if j==i+1 else ell*rho if (i,j)==(0,3) else ell)
    return A
