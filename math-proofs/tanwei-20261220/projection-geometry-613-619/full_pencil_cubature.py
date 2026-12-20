"""A142 finite full-pencil cubature and spectral error budgets.

Nodes and weights are numerical approximations of an exact positive rule.
No numerical interval or probability-law reconstruction is claimed.
"""
from fractions import Fraction as F
from math import cos, factorial, pi, sin, sqrt


def pencil_node_count(codimension,degree):
    s,l=codimension,degree
    if not all(isinstance(z,int) for z in (s,l)) or not (s>=1 and l>=0):
        raise ValueError("need positive integer codimension and nonnegative degree")
    return (2*l+1)*(l+1)**(s-1)


def degree_for_views(codimension,maximum_views):
    if not isinstance(maximum_views,int) or maximum_views<1:
        raise ValueError("need at least one view")
    lo,hi=0,1
    while pencil_node_count(codimension,hi)<=maximum_views:
        hi*=2
    while hi-lo>1:
        m=(lo+hi)//2
        if pencil_node_count(codimension,m)<=maximum_views:
            lo=m
        else:
            hi=m
    return lo


def _beta(j,a):
    return j*(j+2*a)/((2*j+2*a)**2-1)


def _monic(n,x,a):
    if not n:
        return 1.
    u,v=1.,x
    for j in range(1,n):
        u,v=v,x*v-_beta(j,a)*u
    return v


def _gauss_symmetric(n,a):
    roots=[]
    for j in range(1,n+1):
        tn=[-1.]+roots+[1.]
        roots=[]
        for l,h in zip(tn,tn[1:]):
            fl=_monic(j,l,a)
            for _ in range(55):
                m=(l+h)/2
                fm=_monic(j,m,a)
                if fm==0.:
                    l=h=m
                    break
                if (fm>0)==(fl>0):
                    l=m
                else:
                    h=m
            roots.append((l+h)/2)
    out=[]
    for x in roots:
        t,u,S=0.,1.,1.
        for j in range(1,n):
            v=(x*u-(sqrt(_beta(j-1,a))*t if j>1 else 0.))/sqrt(_beta(j,a))
            S+=v*v
            t,u=u,v
        out.append((x,1/S))
    return out


def pencil_cubature(codimension,degree):
    """Float nodes theta in S^s of the positive exact-2*degree rule.

    For U the first k-1 coordinate axes of R^d, query E=U+R*theta with
    theta placed in the trailing s+1 coordinates. Weights are normalized.
    Numerics are intended for modest orders; exact nodes are Gauss-Jacobi
    roots/weights and equally spaced circular angles as explained in #619.
    """
    s,l=codimension,degree
    pencil_node_count(s,l)
    if s==1:
        n=2*l+1
        for j in range(n):
            t=2*pi*j/n
            yield (cos(t),sin(t)),1/n
        return
    inner=list(pencil_cubature(s-1,l))
    for t,w in _gauss_symmetric(l+1,F(s-2,2)):
        h=sqrt(max(0.,1-t*t))
        for x,y in inner:
            yield (t,)+tuple(h*z for z in x),w*y


def exact_unit_sphere_moment(exponents):
    """Exact monomial average on unit sphere in len(exponents) coordinates."""
    n=len(exponents)
    if n<2 or any(not isinstance(j,int) or j<0 for j in exponents):
        raise ValueError("need >=2 nonnegative integer exponents")
    if any(j%2 for j in exponents):
        return F(0)
    a=1
    for j in exponents:
        for k in range(1,j,2):
            a*=k
    b=1
    for i in range(sum(exponents)//2):
        b*=n+2*i
    return F(a,b)


def taylor_radial_squared(dimension,projection_dimension,degree,radius,
                          total_variation=2):
    """Radial remainder part of squared H^-1 bound; omit surface constant.

    This is R^s times the k-dimensional radial integral of the squared
    Taylor remainder against r^-2, with s=d-k and no solid-angle area.
    """
    d,k,l=dimension,projection_dimension,degree
    R,V=F(radius),F(total_variation)
    if not all(isinstance(z,int) for z in (d,k,l)) or not (1<=k<d and l>=0 and R>0 and V>=0):
        raise ValueError("invalid geometry or Taylor data")
    return V*V*R**(2*l+d)/((2*l+k)*factorial(l+1)**2)
