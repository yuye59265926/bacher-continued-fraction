"""A370: synthesize arbitrary-order inverse-resistance contact on a square chain.
All edges/targets/base weights exact rational; one weak terminal chord.
Pure affine target path. Standard library only, no graph inverse inside design().
"""
from fractions import Fraction as F
from math import prod,factorial
from decimal import Decimal,localcontext

def numerator(k):
    """Descending derivatives of f(x)=sqrt(1+3*x^2).
    Returns ascending coefficients of P_k, f^(k)=P_k/(1+3*x^2)^(k-1/2).
    """
    p=[F(1)]
    for j in range(k):
        q=[F(0)]*(len(p)+1)
        for i,a in enumerate(p):
            if i:
                q[i-1]+=i*a
            q[i+1]+=3*(i+1-2*j)*a
        while len(q)>1 and q[-1]==0:
            q.pop()
        p=q
    return p

def value(p,x):
    out=F(0)
    for c in reversed(p):
        out=out*x+c
    return out

def design(order,opening=True,compact_even=True):
    """Return vertices, edges, weights0, targets0, target slope, lead difference.
    lead is first coefficient of pre-chord actual resistance minus chord target.
    """
    k=order
    if not isinstance(k,int) or k<2:
        raise ValueError("integer order >=2")
    p=numerator(k)
    compact=bool(compact_even and k%2==0)
    if compact:
        q,beta=F(0),F(1)
        n=k//2
        powers=[j*j for j in range(1,n+1)]
    else:
        n=k-1
        powers=list(range(1,n+1))
        for j in range(1,k+2):
            z=F(j,10*(k+1))
            q=2*z/(1-3*z*z)
            beta=(1+3*z*z)/(1-3*z*z)
            if value(p,q):
                break
        else:
            raise AssertionError("derivative polynomial root bound")
    gamma=value(p,q)/(beta**(2*k-1)*factorial(k))
    assert gamma
    sgn=(1 if gamma>0 else -1)*(1 if opening else -1)
    cols=[]; W=[]; L=[]; K=[]; modes=[];ell=F(0);kappa=F(0)
    for j,u in enumerate(powers,1):
        c=F(sgn,(u if compact else u*u)*prod(u-v for v in powers if v!=u))
        # Low/mixed versus paired color order in the two paths.
        tags=(1,-1,1,-1) if c>0 else (1,1,-1,-1)
        scale=3*c if c>0 else -3*c/2
        i=3*(j-1)
        cols.extend(((i,i+1),(i+1,i+3),(i,i+2),(i+2,i+3)))
        W.extend(1/(scale*((1+beta)/3+t*q)) for t in tags)
        L.extend(scale*(1+t*q)/2 for t in tags)
        K.extend(scale*t*j/2 for t in tags)
        intercept=scale/3 if c>0 else 4*scale/3
        ell+=intercept+c*beta
        kappa+=c*(3*q/beta)*j
        modes.append((j,c,scale,tags))
    cols.append((0,3*n)); W.append(F(0));L.append(ell);K.append(kappa)
    assert sum(c*j**k for j,c,p,t in modes)==sgn
    return dict(order=k,vertices=3*n+1,edges=tuple(cols),weights=tuple(W),targets=tuple(L),
                slope=tuple(K),lead=sgn*gamma,q=q,beta=beta,modes=tuple(modes),compact=compact)

def mismatch(plan,t,digits=65):
    """Numerical prespecified terminal series-vs-affine target difference.
    Exact coefficient is in design(); the Decimal display is not an enclosure.
    """
    with localcontext() as ctx:
        ctx.prec=digits
        D=lambda q:Decimal(q.numerator)/Decimal(q.denominator)
        if isinstance(t,F):
            t=D(t)
        else:
            t=Decimal(t)
        q,beta=D(plan["q"]),D(plan["beta"])
        return sum(D(c)*((1+3*(q+j*t)**2).sqrt()-beta-(3*q/beta)*j*t)
                   for j,c,_,_ in plan["modes"])

if __name__=="__main__":
    for k in (3,4,9):
        q=design(k)
        print("order",k,"edges",len(q["edges"]),"lead",q["lead"])
