"""A422: exact finite tree Cailliez extremum, proved for m>=8.

The evaluator returns the boundary-star supremum candidate for all m>=3;
theorems for smaller m are not inferred from it. Standard library only.
Lengths normalized to marked radius one unless diameter supplied.
"""
from fractions import Fraction as Q
from math import isqrt


def _sgn(x):
    return (x>0)-(x<0)


def surd_compare(A,d,B,e):
    """Sign of (sqrt(A)-d)-(sqrt(B)-e), for nonnegative radicals."""
    if A<0 or B<0: raise ValueError("negative radicand")
    delta=d-e
    if delta<0: return -surd_compare(B,e,A,d)
    if not delta: return _sgn(A-B)
    t=A-B-delta**2
    if t<0: return -1
    return _sgn(t*t-4*delta*delta*B)


def evaluation(m,p):
    if type(m) is not int or type(p) is not int or not 1<=p<m or m<3:
        raise ValueError("need m>=3 integer and 1<=p<m")
    q=m-p
    return 2*p*q*(m-2),2*q


def maximizing_counts(m):
    if type(m) is not int or m<3:
        raise ValueError("need m>=3 integer")
    p=(m+isqrt(2*m))//2
    candidates=tuple(sorted({max(1,min(m-1,i)) for i in (p,p+1)}))
    A,d=evaluation(m,candidates[0])
    out=[candidates[0]]
    for q in candidates[1:]:
        B,e=evaluation(m,q)
        sign=surd_compare(B,e,A,d)
        if sign>0:
            A,d=B,e
            out=[q]
        elif sign==0:
            out.append(q)
    return tuple(out),(A,d,m)


def sqrt_interval(y,bits=48):
    y=Q(y)
    if y<0 or bits<1: raise ValueError("need radicand>=0 and bits>=1")
    s=1<<bits
    a=Q(isqrt(y.numerator*s*s//y.denominator),s)
    return a,(a if a*a==y else a+Q(1,s))


def threshold(m,diameter=2,bits=48):
    """Outward dyadic bracket and exact optimum count/radical metadata."""
    p,(A,d,m)=maximizing_counts(m)
    R=Q(diameter)/2
    if R<0: raise ValueError("nonnegative diameter")
    a,b=sqrt_interval(A,bits)
    return {"lo":R*max(Q(0),(a-d)/m),"hi":R*max(Q(0),(b-d)/m),
            "long_counts":p,"surd":(A,d,m),"tree_wide":m>=8}


def signed_upper(p,c,y,norm2):
    """Sharp-interface signed test for radius and each sign's mass both one.

    Requires c>=0, 0<=y<=1 the oriented signed root-distance mean, p>=1
    the number of positive charges, norm2 the full squared norm. This is
    an upper bound for the zero-sum squared-distance form at addend c.
    """
    c,y,norm2=map(Q,(c,y,norm2))
    if type(p) is not int or p<1 or c<0 or not 0<=y<=1 or norm2<0:
        raise ValueError("out of certificate domain")
    return (2-4*(c+1)/p)*y*y + 2*(1-y*y)/(c+2)-c*c*norm2


if __name__=="__main__":
    for m in (10,11,12,13,18,32,49,98):
        print(m,threshold(m))
