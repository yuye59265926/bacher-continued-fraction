"""A316: exact minimum-size affine moment stencils for one top coefficient.

Fractions for rational probes and certificates. Chebyshev coordinates are
floating displays, their weights are exact. A known lower-degree affine
anchor is not interchangeable with known top homogeneous coefficients.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod, cos, pi


def multi(a):
    a=tuple(a)
    if not a or any(type(k) is not int or k<0 for k in a):
        raise ValueError("nonempty nonnegative integer multi-index")
    return a


def powers(n,D):
    """All n-variate exponents of degree <=D, in deterministic order."""
    if n==0:
        return ((),)
    return tuple((k,*b) for k in range(D+1) for b in powers(n-1,D-k))


def monomial(x,a):
    return prod((F(v)**k for v,k in zip(x,a)),start=F(1))


def minimal_size(a):
    return prod(k+1 for k in multi(a))


def _boxes(a,box):
    B=tuple((F(x),F(y)) for x,y in box)
    if len(B)!=len(a) or any(x>=y for x,y in B):
        raise ValueError("a nondegenerate interval for each axis is required")
    return B


def gain(a,box):
    """Optimal uniform absolute noise amplification for polynomial evaluations."""
    a=multi(a);B=_boxes(a,box)
    return prod((F(2**(2*k-1))/(y-x)**k for k,(x,y) in zip(a,B) if k),
                start=F(1))


def tensor_plan(a,box,*,ideal=False):
    """Exact rational tensor menu or approximate algebraic Chebyshev coordinates."""
    a=multi(a);B=_boxes(a,box)
    menus=[]
    for k,(l,h) in zip(a,B):
        if k==0:
            menus.append((((l+h)/2,F(1)),))
            continue
        if ideal:
            A=F(2**(2*k-1))/(h-l)**k
            menus.append(tuple((float((l+h)/2)+float((h-l)/2)*cos(j*pi/k),
                                (-1)**j*A/k*(F(1,2) if j in (0,k) else F(1)))
                               for j in range(k+1)))
        else:
            t=tuple(l+(h-l)*j/k for j in range(k+1))
            menus.append(tuple((v,1/prod((v-w for w in t if w!=v),start=F(1)))
                               for v in t))
    return tuple((tuple(x for x,w in S),prod((w for x,w in S),start=F(1)))
                 for S in product(*menus))


def _points(P,n):
    P=tuple(dict.fromkeys(tuple(map(F,p)) for p in P))
    if any(len(p)!=n for p in P):
        raise ValueError("point has wrong dimension")
    return P


def solve(A,b,n):
    """Rational linear system, free variables zero; None if inconsistent."""
    M=[list(map(F,row))+[F(v)] for row,v in zip(A,b)]
    if any(len(row)!=n+1 for row in M):
        raise ValueError("wrong number of linear variables")
    piv=[]
    for j in range(n):
        i=len(piv)
        k=next((k for k in range(i,len(M)) if M[k][j]),None)
        if k is None:
            continue
        M[i],M[k]=M[k],M[i]
        t=M[i][j]
        M[i]=[v/t for v in M[i]]
        for k,row in enumerate(M):
            if k!=i and row[j]:
                M[k]=[a-row[j]*c for a,c in zip(row,M[i])]
        piv.append(j)
    if any(not any(row[:-1]) and row[-1] for row in M):
        return None
    out=[F(0)]*n
    for i,j in enumerate(piv):
        out[j]=M[i][-1]
    return tuple(out)


def finite_witness(a,points,known=()):
    """A null polynomial with target coefficient one, or None if impossible.

    known lists other supplied coefficient positions. The degree D is
    |a|. The theorem guarantees a witness below minimum size when known
    positions are degree-D and smaller than a in some monomial order.
    """
    a=multi(a);n=len(a);D=sum(a)
    P=_points(points,n)
    K={tuple(c) for c in known}
    if a in K:
        raise ValueError("target is already known")
    B=tuple(b for b in powers(n,D) if b not in K)
    A=[[monomial(p,b) for b in B] for p in P]
    A.append([int(b==a) for b in B])
    w=solve(A,[F(0)]*len(P)+[F(1)],len(B))
    return None if w is None else {b:v for b,v in zip(B,w) if v}


def check_minimal_geometry(a,points):
    """Full polynomial class: find monic axis relations certifying a minimal set.

    Return p_i=x_i^(a_i+1)+tails of lower total degree, or None.
    This criterion is iff when there are exactly prod(a_i+1) distinct points.
    """
    a=multi(a);P=_points(points,len(a))
    if len(P)!=minimal_size(a):
        return None
    out=[]
    for i,k in enumerate(a):
        B=powers(len(a),k)
        w=solve([[monomial(p,b) for b in B] for p in P],
                [-p[i]**(k+1) for p in P],len(B))
        if w is None:
            return None
        r={b:c for b,c in zip(B,w) if c}
        r[tuple(k+1 if j==i else 0 for j in range(len(a)))]=F(1)
        out.append(r)
    return tuple(out)


def zonal_multi_leads(d,r,e=F(1,10**6),mu=F(1,10**6)):
    """Physical Jacobian rank certificate with r simultaneously fixed masks.

    h=1+e*(z^2-1/d); g_j=mu*z^(2*d^j), j=1,...,r.
    Return leading degree and exact leading coefficients for R and M.
    This algebraic certificate is not code for constructing the full PDE.
    """
    if type(d) is not int or d<2 or type(r) is not int or r<1 or not e or not mu:
        raise ValueError("d>=2, r>=1 and nonzero amplitudes")
    D=d-1
    deg=(2,)+tuple(2*d**j for j in range(1,r+1))
    A=(F(e),)+(F(mu),)*r
    out={}
    for i,*b in powers(r+1,D):
        a=D-i-sum(b)
        k=(a,*b)
        if not any(k):
            continue
        c=F(d*factorial(D),factorial(i)*prod(factorial(t) for t in k))
        lead_r=c*prod(v**j for v,j in zip(A,k))
        lead_m=(c*prod(((1-u)*v)**j for u,v,j in zip(deg,A,k))
                *F(i+sum(j*(1+u) for j,u in zip(k,deg)),D))
        out[(i,*b)]=(sum(u*j for u,j in zip(deg,k)),lead_r,lead_m)
    return out


if __name__=="__main__":
    a=(1,2,1);box=((1,2),(-1,1),(-1,1))
    print("minimum queries",minimal_size(a),"optimal noise gain",gain(a,box))
    points=[(F(5,4),F(-1,2)),(F(5,4),F(1,2)),(F(7,4),F(-2,3)),(F(7,4),F(2,3))]
    print("non-grid minimal equations",check_minimal_geometry((1,1),points))
