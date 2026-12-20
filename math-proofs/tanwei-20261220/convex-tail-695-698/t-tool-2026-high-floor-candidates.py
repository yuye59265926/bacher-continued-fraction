"""A219: exact predecessor and finite phase-gap certificates for two
geometric ladders in p-power coordinates. All arithmetic is Fraction.
A supplied common power ratio must actually agree on both ladders.
"""
from fractions import Fraction as Q


def strict_previous(limit,top,step):
    L,x,r=map(Q,(limit,top,step))
    if not (L>0 and x>0 and 0<r<1):
        raise ValueError("positive descending ladder required")
    if x<L:
        return x
    lo,hi=0,1
    while x*r**hi>=L:
        hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if x*r**mid>=L:
            lo=mid
        else:
            hi=mid
    return x*r**hi


def power_predecessor(W,T,R,rho,sigma):
    """Largest effective p-power STRICTLY below W, including axis limits."""
    W,T,R,rho,sigma=map(Q,(W,T,R,rho,sigma))
    t=strict_previous(W,T,rho)
    r=strict_previous(W,R,sigma)
    best=max(t,r)
    pair=(t,Q(0)) if t>=r else (Q(0),r)
    cutoff=best/2
    probes=0
    x=t
    while x>=cutoff:
        y=strict_previous(W-x,R,sigma)
        if x+y>best:
            best,pair=x+y,(x,y)
        x*=rho
        probes+=1
    y=r
    while y>=cutoff:
        x=strict_previous(W-y,T,rho)
        if x+y>best:
            best,pair=x+y,(x,y)
        y*=sigma
        probes+=1
    return best,pair,probes


def phase_bases(rho,sigma,k,l,offset=1):
    """Power ratios, relative R^p/T^p, integers with rho^k=sigma^l."""
    rho,sigma,off=map(Q,(rho,sigma,offset))
    if not (0<rho<1 and 0<sigma<1 and off>0 and k>=1 and l>=1 and rho**k==sigma**l):
        raise ValueError("invalid common power ratio")
    lam=rho**k
    return lam, tuple(rho**j for j in range(k)), tuple(off*sigma**j for j in range(l))


def fold(x,lam):
    while x<1:
        x/=lam
    while x>=1/lam:
        x*=lam
    return x


def gap_bracket(rho,sigma,k,l,offset,depth):
    """Certified bounds on the largest PHASE successor/precedent p-power ratio."""
    lam,X,Y=phase_bases(rho,sigma,k,l,offset)
    if depth<0:
        raise ValueError("negative offset depth")
    X=tuple(fold(x,lam) for x in X)
    Y=tuple(fold(y,lam) for y in Y)
    end=1/lam
    P={Q(1),end,*X,*Y}
    for j in range(depth+1):
        d=lam**j
        P.update(fold(x+d*y,lam) for x in X for y in Y)
        P.update(fold(d*x+y,lam) for x in X for y in Y)
    from itertools import pairwise
    gaps=list(pairwise(sorted(P)))
    hi=max(b/a for a,b in gaps)
    q=lam**(depth+1)
    tail=[(x,x+max(Y)*q) for x in X]+[(y,y+max(X)*q) for y in Y]
    safe=[(a,b) for a,b in gaps if all(not (b>x and a<y) for x,y in tail)]
    lo=max((b/a for a,b in safe),default=Q(1)) if max(y for x,y in tail)<end else Q(1)
    return lo,hi


def certify_gap(rho,sigma,k,l,offset=1,max_depth=30):
    """Return exact largest gap if reached within the optional search cap."""
    for n in range(max_depth+1):
        lo,hi=gap_bracket(rho,sigma,k,l,offset,n)
        if lo==hi:
            return lo,n
    return None,max_depth


if __name__=="__main__":
    print("strict two-ladder predecessor:",power_predecessor(Q(5,3),1,1,Q(1,10),Q(1,10)))
    print("largest asynchronous p-power phase gap:",certify_gap(Q(1,2),Q(1,4),2,1,Q(3,4)))
