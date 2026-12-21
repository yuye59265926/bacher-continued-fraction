"""A326: mixed-face local symbols for Bernstein degree elevation.
Standard library; P dict exponent tuple = tangent variables, then normal.
Caller certifies weighted positivity and the polynomial's zero set.
"""
from fractions import Fraction as F
from itertools import product
from math import ceil,prod


def norm_poly(P):
    if not P:
        return {}
    d=len(next(iter(P)))
    if any(len(a)!=d or any(j<0 or int(j)!=j for j in a) for a in P):
        raise ValueError("wrong exponent format")
    return {tuple(map(int,a)):F(c) for a,c in P.items() if c}


def evaluate(P,x):
    return sum((F(c)*prod(F(v)**j for v,j in zip(x,a)) for a,c in P.items()),F(0))


def fall_coeffs(j):
    """Coefficients of (x)_j in ascending powers."""
    a=[1]
    for k in range(j):
        b=[0]*(len(a)+1)
        for i,v in enumerate(a):
            b[i]-=k*v
            b[i+1]+=v
        a=b
    return tuple(a)


def normal_fall(P,t):
    Q={}
    for a,c in P.items():
        S=tuple(tuple((j,w) for j,w in enumerate(fall_coeffs(k)) if w) for k in a[t:])
        for B in product(*S):
            b=a[:t]+tuple(i for i,v in B)
            Q[b]=Q.get(b,F(0))+c*prod(v for i,v in B)
    return norm_poly(Q)


def laplace_tangent(P,cov):
    Q={}
    t=len(cov)
    for a,c in P.items():
        for i in range(t):
            for j in range(t):
                v=a[i]*(a[j]-int(i==j))
                if v:
                    b=list(a)
                    b[i]-=1
                    b[j]-=1
                    b=tuple(b)
                    Q[b]=Q.get(b,F(0))+c*v*cov[i][j]
    return norm_poly(Q)


def mixed_symbol(P,z_tangent):
    """Q=exp(-L_T/2) F_normal P for a nonvertex proper simplex face."""
    P=norm_poly(P)
    z=tuple(map(F,z_tangent))
    t=len(z)
    if not P or not 0<t<len(next(iter(P))) or min(z)<=0 or sum(z)>=1:
        raise ValueError("need positive-dimensional proper face and omitted positive barycentric coordinate")
    cov=tuple(tuple(x*int(i==j)-x*y for j,y in enumerate(z)) for i,x in enumerate(z))
    term=normal_fall(P,t)
    ans=term.copy()
    j=0
    while term:
        j+=1
        term={a:-v/(2*j) for a,v in laplace_tangent(term,cov).items()}
        for a,v in term.items():
            ans[a]=ans.get(a,F(0))+v
    return norm_poly(ans)


def normal_cap(P,Q,t,margin):
    """Only sum(v)<=cap can contain the negative symbol minimum.
    Assumes P positive weighted-homogeneous degree 2k with
    P(y,v)>=margin*max(||y||_infty,sqrt(sum(v)))^(2k) for v>=0.
    margin is supplied, not proved by this routine.
    """
    P,Q=norm_poly(P),norm_poly(Q)
    m=F(margin)
    if m<=0 or len({sum(a[:t])+2*sum(a[t:]) for a in P})!=1:
        raise ValueError("weighted homogeneous form and positive margin required")
    p=next(iter(P))
    k=sum(p[:t])+2*sum(p[t:])
    D={a:Q.get(a,F(0))-P.get(a,F(0)) for a in set(P)|set(Q)}
    if any(c and sum(a[:t])+2*sum(a[t:])>k-2 for a,c in D.items()):
        raise ValueError("expected weight drop of at least two")
    return max(1,ceil(sum(map(abs,D.values()))/m))


def normal_slice(Q,t,v):
    """Evaluate the normal integer layers, returning a tangent polynomial."""
    out={}
    for a,c in Q.items():
        if len(a)!=t+len(v):
            raise ValueError("bad dimensions")
        key=a[:t]
        out[key]=out.get(key,F(0))+c*prod(F(x)**j for x,j in zip(v,a[t:]))
    return norm_poly(out)


def counter_coefficient(N,a,b):
    """Bernstein coefficient of (1+2u)(x-1/2)^2+u^4, exact."""
    if N<4 or not 0<=a<=N or not 0<=b<=N-a:
        raise ValueError("bad Bernstein node")
    X=F(a)-F(N,2)
    Y=F(a)-F(N-1,2)
    g=F(b*(b-1)*(b-2)*(b-3),N*(N-1)*(N-2)*(N-3)) if b>=4 else F(0)
    return (-F(1,4*(N-1))-F(b,2*N*(N-2))+X*X/(N*(N-1))+
            F(2*b,N)*Y*Y/((N-1)*(N-2))+g)


def counter_minimum(N):
    """Exact minimum over all nodes of the degenerate example in O(N) candidates."""
    if N<4:
        raise ValueError("N>=4 required")
    out=None
    for b in range(N+1):
        # Continuous center of the convex tangent quadratic lies in [(N-1)/2,N/2].
        x0=min(N-b,(N-1)//2)
        for a in set((x0,min(N-b,x0+1),min(N-b,x0+2))):
            u=(counter_coefficient(N,a,b),(a,b))
            if out is None or u<out:
                out=u
    return out
