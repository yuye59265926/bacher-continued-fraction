"""A329: exact segment-Bernstein obstruction and cusp slab certificates.
No dependencies except the Python standard library. Inputs use int/Fraction.
See #806 for proven asymptotic regimes and the precise slab domain.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def Q(x):
    if not isinstance(x, (int,F)):
        raise TypeError("use int/Fraction rather than float")
    return F(x)


def params(r,s,A,H,C):
    if type(r) is not int or type(s) is not int or not (2 <= r <= s):
        raise ValueError("require integers 2 <= r <= s")
    A,H,C=map(Q,(A,H,C))
    if min(A,H,C)<=0 or 4*A*C<=H*H:
        raise ValueError("need positive A,H,C and 4*A*C>H^2")
    return A,H,C


def cusp(r,s,A=1,H=2,C=2):
    A,H,C=params(r,s,A,H,C)
    return {(2,0):A,(1,s):-H,(0,2*r):C}


def segment_bernstein(poly, p, q, degree=None):
    """b_0,...,b_D on (1-t)p+t*q; works for arbitrary bivariate polynomials."""
    p,q=tuple(map(Q,p)),tuple(map(Q,q))
    if len(p)!=2 or len(q)!=2 or p==q:
        raise ValueError("two distinct plane endpoints required")
    d=max((i+j for i,j in poly),default=0)
    D=d if degree is None else degree
    if type(D) is not int or D<d:
        raise ValueError("insufficient Bernstein degree")
    u,v=q[0]-p[0],q[1]-p[1]
    coeff=[F(0)]*(d+1)
    for (i,j), c in poly.items():
        if min(i,j)<0:
            raise ValueError("negative monomial exponent")
        c=Q(c)
        for h in range(i+1):
            x=comb(i,h)*p[0]**(i-h)*u**h
            for k in range(j+1):
                coeff[h+k]+=c*x*comb(j,k)*p[1]**(j-k)*v**k
    return tuple(sum(coeff[j]*comb(k,j)/comb(D,j) for j in range(min(k,d)+1))
                 for k in range(D+1))


def incompatibilities(poly, points, degree=None, eps=0):
    """All obstructed pairs; each tuple (i,j,k,deficit) certifies a negative b_k."""
    eps=Q(eps)
    out=[]
    for i,j in combinations(range(len(points)),2):
        bs=segment_bernstein(poly,points[i],points[j],degree)
        k=min(range(len(bs)),key=bs.__getitem__)
        if bs[k]+eps<0:
            out.append((i,j,k,-bs[k]-eps))
    return tuple(out)


def chord_panel(r,s,eps,degree=None,A=1,H=2,C=2):
    """Produces a pairwise-incompatible point set for r<=s<2r-1.
    Returns exact points, height exponents, tested index, and constants.
    The lower bound is len(points) for arbitrary real triangular covers.
    """
    A,H,C=params(r,s,A,H,C)
    eps=Q(eps)
    k=s+1
    if eps<=0 or k>=2*r:
        raise ValueError("require eps>0 and s+1<2*r")
    D=max(2*r,k) if degree is None else degree
    if type(D) is not int or D<2*r:
        raise ValueError("Bernstein degree below polynomial degree")
    m=2*r-k
    v=comb(D,k)
    kap=min(F(1),H/(4*A*v))
    c=H*kap/(4*v)
    g=1
    while C*F(1,2**(m*g))>c:
        g+=1
    h=2
    points,exps=[],[]
    while eps<=c*F(1,2**(2*s*h)):
        b=F(1,2**h)
        points.append((kap*b**s,b))
        exps.append(h)
        h+=g+(2*(s-r)*h+m-1)//m
    return {"points":tuple(points),"exponents":tuple(exps),"index":k,
            "degree":D,"kappa":kap,"margin":c,"gap":g}


def slab_rectangles(r,s,eps,A=1,H=2,C=2):
    """Explicit certified strips on [0,1] x [0,b0] in the log-log regime.
    Returns b0 and bottom-up (y0,y1,x_split) rows; both rectangles of
    each row certify f+eps in total degree D>=2r. It omits [b0,1] in y.
    """
    A,H,C=params(r,s,A,H,C)
    eps=Q(eps)
    if eps<=0 or not (r<s<2*r-1):
        raise ValueError("require eps>0 and r<s<2*r-1")
    t=2*r-s
    gam=(1+F(s,t))/2
    u,v=gam.numerator,gam.denominator
    h=1
    while ((u-v)*h < v or H/A*F(1,2**(s*h))>F(1,2)
           or (H*H/(A*C))**v>2**((s*v-t*u)*h)):
        h+=1
    b0=F(1,2**h)
    rows=[]
    while True:
        b=F(1,2**h)
        X=H/A*b**s
        if eps>=H*X*b**s:
            rows.append((F(0),b,X))
            break
        hn=u*h//v
        assert hn>h
        a=F(1,2**hn)
        assert H*X<=C*a**t
        rows.append((a,b,X))
        h=hn
    return b0,tuple(reversed(rows))


def fan_slabs(rows):
    """Conforming triangulation of the above full-width rows.
    Each row (y0,y1,x) may include its own different vertical seam x.
    The added center fans refine the two diagonal splits of its rectangles.
    Neighboring rows partition shared horizontal edges identically.
    """
    rows=tuple(rows)
    for i,(a,b,x) in enumerate(rows):
        if not (0<=a<b and 0<x<1) or (i and rows[i-1][1]!=a):
            raise ValueError("invalid rows or missing adjacency")
        low=rows[i-1][2] if i else x
        high=rows[i+1][2] if i+1<len(rows) else x
        for L,R in ((F(0),x),(x,F(1))):
            path=[(L,a)]
            if L<low<R:
                path.append((low,a))
            path.extend(((R,a),(R,b)))
            if L<high<R:
                path.append((high,b))
            path.append((L,b))
            mid=((L+R)/2,(a+b)/2)
            for j,u in enumerate(path):
                yield (mid,u,path[(j+1)%len(path)])


if __name__=="__main__":
    e=F(1,2**256)
    for r,s in ((3,3),(3,4)):
        panel=chord_panel(r,s,e)
        print("r,s",r,s,"incompatible samples",len(panel["points"]))
    b0,rows=slab_rectangles(3,4,e)
    print("log-log local proof: y cap", b0, "rows",len(rows))
