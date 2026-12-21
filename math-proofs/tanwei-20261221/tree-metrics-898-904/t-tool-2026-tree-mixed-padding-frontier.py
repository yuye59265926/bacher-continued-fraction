"""A424: rational two-parameter tree Euclideanization frontier.

Inputs use d^2 + 2*a*d + b off the diagonal. Here a is a length,
b is a squared length, and R is half the original marked diameter.
Output is worst-case over trees, not a fixed-tree threshold.
"""
from fractions import Fraction as Q
from math import isqrt


def _sqrt_upper(x,bits=40):
    x=Q(x)
    s=1<<bits
    t=Q(isqrt(x.numerator*s*s//x.denominator),s)
    return t if t*t==x else t+Q(1,s)


def star_candidates(m,c):
    """Long arm counts maximizing the radius-one collapsed-star lower."""
    if type(m) is not int or m<4:
        raise ValueError("m must be an integer >=4")
    c=Q(c)
    if c<0: raise ValueError("nonnegative linear addend")
    p0=Q(m,2)+c+1
    p=p0.numerator//p0.denominator
    candidates=tuple(sorted({max(1,min(m-1,j)) for j in (p,p+1)}))
    def score(j):
        return 2*(j-2*(c+1))*Q(m-j,m)
    L=max(Q(0),*(score(j) for j in candidates))
    return L,tuple(j for j in candidates if score(j)==L)


def linear_cutoff_bracket(m,R=1):
    """Worst pure-linear intercept's radius-scaled lower and upper."""
    if type(m) is not int or m<4:
        raise ValueError("m must be an integer >=4")
    R=Q(R)
    if R<=0: raise ValueError("positive marked radius required")
    low=Q(m-3,2)
    if m>=32:
        high=Q(m-1,2)+Q(4*m,m-1)
    else:
        a=_sqrt_upper(Q(m,2))
        high=max(min(Q(p,2)+2*a,Q(p,2)+Q(4*m,p)) for p in range(1,m))
    return R*low,R*high


def frontier(m,a,R=1,*,refine=False):
    """Return rational bracket of worst b, and whether closed here.

    refine=True optionally evaluates the sharper O(m) projected parabola.
    The (m=4,a=0) exact value uses #901's small finite certificate.
    The 'attainable_counts' label refers only to actual distinct marks
    in the first, basic exact branch, not to the open upper/lower bracket.
    """
    a,R=Q(a),Q(R)
    if a<0 or R<=0: raise ValueError("nonnegative a and positive R required")
    c=a/R
    L,counts=star_candidates(m,c)
    k=2/(c+2)
    W=k*Q(m*m//4,m)
    U=max(L,W)
    basic_exact=U==L
    if refine and c>0 and not basic_exact:
        eta=c/(4*(c+2)**2)
        v=[]
        for p in range(1,m):
            A=2-4*(c+1)/p
            t=min(Q(1),max(Q(0),(k-A)/(2*eta)))
            v.append((A+(k-A)*t-eta*t*t)*Q(p*(m-p),m))
        U=min(U,max(L,*v))
    cutoff=linear_cutoff_bracket(m,R)[1]
    if a>=cutoff:
        assert L==0
        U=Q(0)
    if m==4 and not c:
        assert L==Q(1,2)
        U=L
    attainment=tuple(p for p in counts if m-p==1) if (basic_exact and L>0) else ()
    if m==4 and not c:
        attainment=(3,)
    return {"lower":R*R*L,"upper":R*R*U,"exact":L==U,
            "star_counts":counts,"attainable_counts":attainment,
            "projection_floor":R*R*W}


def linear_form_upper(m,p,E,y):
    """Bound normalized z'D^2 z from cut energy E and signed mean y.

    Assumes both sign masses normalized to one, diameter two, y>=0,
    and p positive labels after orientation. Returns rational upper from
    tangent-template completion (not an estimator for equality).
    """
    if type(m) is not int or type(p) is not int or not 1<=p<m:
        raise ValueError("bad mark or sign count")
    E,y=Q(E),Q(y)
    if not 0<=y<=1 or E<y*y/p:
        raise ValueError("inconsistent cut witness inputs")
    return (2*p+Q(16*m,p))*E


if __name__=="__main__":
    for m in (4,6,7,11,64):
        print(m,frontier(m,0),linear_cutoff_bracket(m))
