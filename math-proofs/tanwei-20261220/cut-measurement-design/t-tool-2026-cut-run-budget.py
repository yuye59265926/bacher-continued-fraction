"""A275. Integer budget and exact equal-weight schedules for raw graph cuts.

Only all-size, complete-edge-space E-optimum; n>=5, repeated cuts allowed.
budget_divisor is a necessary divisor, not generally sufficient.
A certified exact optimum at n=9 has 234 cuts.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, isqrt, lcm


def relaxed(n):
    """Return (shell probabilities, optimal minimum eigenvalue)."""
    if not isinstance(n,int) or n<5:
        raise ValueError("require n>=5")
    s=isqrt(n-2)
    s-=(s-n)%2
    k=(n-s)//2
    l=s*s
    z=n-2
    if l==z:
        return ((k,F(1)),), F(n*n-z,4*n*(n-1))
    r=(s+2)**2
    D=n*n+z-l-r
    a,b=z-l,r-z
    p=F(b*(n*n-r),(r-l)*D)
    V=(n*n-z-F(a*b,D))/(4*n*(n-1))
    return ((k,p),(k-1,1-p)),V


def _incl(n,k,j):
    return F(comb(k,j),comb(n,j)) if k>=j else F(0)


def budget_conditions(n):
    """Exact forced concentrations per run (before multiplying by N)."""
    shells,V=relaxed(n)
    q={"anchor_nonzero_four_pattern":V/4}
    if len(shells)==1:
        k,_=shells[0]
        for j in range(1,5):
            q[f"shell_{k}_inclusion_{j}"]=_incl(n,k,j)
    else:
        for k,p in shells:
            for j in range(3):
                q[f"shell_{k}_inclusion_{j}"]=p*_incl(n,k,j)
        g=gcd(*(n-2*k for k,p in shells))
        q["weighted_triple_over_gcd"]=sum(p*(n-2*k)*_incl(n,k,3)
                                         for k,p in shells)/g
    return q


def budget_divisor(n):
    return lcm(*(x.denominator for x in budget_conditions(n).values()))


def _record(n,items):
    rec={}
    for side,b in items:
        S=frozenset(side)
        if (not isinstance(b,int) or b<0 or
             any(not isinstance(i,int) or not 0<=i<n for i in S)):
            raise ValueError("invalid cut multiplicity or label")
        if 2*len(S)>n:
            S=frozenset(range(n))-S
        if b:
            rec[S]=rec.get(S,0)+b
    return rec


def verify_schedule(n,items):
    """Exact iff full-optimum equal-weight multiset. Not a schedule search."""
    shells,V=relaxed(n)
    r=_record(n,items)
    N=sum(r.values())
    if not N or N%budget_divisor(n):
        return False
    W={}
    for S,b in r.items():
        W[len(S)]=W.get(len(S),0)+b
    if {k:F(b,N) for k,b in W.items()}!=dict(shells):
        return False
    m=N*(1-4*V)
    return all(sum(b*(-1)**sum(i in S for i in T) for S,b in r.items())==m
               for j in (2,4) for T in combinations(range(n),j))


def nine_from_triples(h,u):
    """Produce all exact 9-point schedules from the nonnegative triple interface.

    Input u maps sorted 3-tuples to integers; unspecified triples are zero.
    Output (small side tuple, multiplicity). Checks the conditions, not h-min.
    """
    if not isinstance(h,int) or h<1:
        raise ValueError("require positive h=N/78")
    T=tuple(combinations(range(9),3))
    if any(x not in T or not isinstance(y,int) or not 0<=y<=h for x,y in u.items()):
        raise ValueError("invalid triple multiplicity")
    a=lambda X:u.get(X,0)
    for e in combinations(range(9),2):
        if sum(a(tuple(sorted(e+(x,)))) for x in range(9) if x not in e)!=2*h:
            raise ValueError("triple weights fail pair sum")
    Q=tuple(combinations(range(9),4))
    b={X:sum(a(T) for T in combinations(X,3))-h for X in Q}
    if min(b.values())<0:
        raise ValueError("negative 4-set multiplicity")
    return tuple((X,h-a(X)) for X in T if h>a(X))+tuple((X,y) for X,y in b.items() if y)


def nine_minimum_schedule():
    """234-cut witness from affine lines in the 3x3 grid."""
    def off_line(T):
        return any(sum(key(p) for p in T)%3 for key in
                   (lambda p:p//3,lambda p:p%3))
    u={T:int(off_line(T)) for T in combinations(range(9),3)}
    return nine_from_triples(3,u)
