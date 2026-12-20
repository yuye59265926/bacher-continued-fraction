"""Exact 1D empirical-mixture transport and flux energy on rational histograms.

Blocks are (left,right,density); overlaps add. Background atoms may be
supplied as well. Contaminants are finite (location,weight) lists. For
integer p>=1 gives exact mixture Wp^p and the integral |G|^p f^(1-p).
The theorem accommodates more general densities/measures than this tool.
"""
from fractions import Fraction as F
from math import inf


def _atoms(A):
    x={}
    for v,w in A:
        v,w=F(v),F(w)
        if w<0:
            raise ValueError("negative atom mass")
        if w:
            x[v]=x.get(v,F(0))+w
    return x


def _blocks(B):
    r=tuple(tuple(map(F,b)) for b in B)
    if any(l>=u or w<0 for l,u,w in r):
        raise ValueError("need valid nonnegative density blocks")
    return r


def _p(p):
    if int(p)!=p or p<1:
        raise ValueError("exact rational version needs integer p>=1")
    return int(p)


def _density(B,x):
    return sum((w for l,u,w in B if l<=x<u),F(0))


def flux_energy(blocks,mu,nu,p=2):
    """Only the density of the background is used, not its singular part."""
    p=_p(p)
    B=_blocks(blocks)
    X,Y=_atoms(mu),_atoms(nu)
    if sum(X.values())!=1 or sum(Y.values())!=1:
        raise ValueError("contaminants must be probability measures")
    if sum((u-l)*w for l,u,w in B)>1:
        raise ValueError("background density mass cannot exceed one")
    K=sorted(set(X)|set(Y)|{z for l,u,w in B for z in (l,u)})
    g=F(0)
    val=F(0)
    for a,b in zip(K,K[1:]):
        g+=X.get(a,0)-Y.get(a,0)
        if not g:
            continue
        if p==1:
            val+=(b-a)*abs(g)
            continue
        f=_density(B,(a+b)/2)
        if not f:
            return inf
        val+=(b-a)*abs(g)**p/f**(p-1)
    return val


def _pieces(B,X):
    K=sorted(set(X)|{z for l,u,w in B for z in (l,u)})
    q=F(0)
    out=[]
    for i,x in enumerate(K):
        w=X.get(x,0)
        if w:
            out.append((q,q+w,F(0),x))
            q+=w
        if i+1==len(K):
            break
        y=K[i+1]
        f=_density(B,(y+x)/2)
        if f:
            mass=f*(y-x)
            out.append((q,q+mass,1/f,x-q/f))
            q+=mass
    if q!=1:
        raise ValueError("mixed law is not a probability")
    return out


def _integrate_abs(lo,hi,c,d,p):
    if not c:
        return (hi-lo)*abs(d)**p
    a,b=c*lo+d,c*hi+d
    return (b*abs(b)**p-a*abs(a)**p)/(c*(p+1))


def mixture_cost(blocks,base_atoms,mu,nu,t,p=2):
    """Exact Wp**p for common histogram+atoms background, atomic perturbations."""
    p=_p(p)
    t=F(t)
    if not 0<=t<=1:
        raise ValueError("need 0<=t<=1")
    B=_blocks(blocks)
    P,U,V=map(_atoms,(base_atoms,mu,nu))
    if sum(P.values())+sum((b-a)*w for a,b,w in B)!=1:
        raise ValueError("background must have total mass one")
    if sum(U.values())!=1 or sum(V.values())!=1:
        raise ValueError("contaminants must be probability measures")
    B=tuple((a,b,(1-t)*f) for a,b,f in B if f and t<1)
    def mix(R):
        return {x:(1-t)*P.get(x,0)+t*R.get(x,0) for x in set(P)|set(R)}
    X,Y=_pieces(B,mix(U)),_pieces(B,mix(V))
    i=j=0
    c=F(0)
    while i<len(X) and j<len(Y):
        a,b,u,v=X[i]
        d,e,s,w=Y[j]
        lo,hi=max(a,d),min(b,e)
        if hi>lo:
            c+=_integrate_abs(lo,hi,u-s,v-w,p)
        if b<=e:
            i+=1
        if e<=b:
            j+=1
    return c


def endpoint_regime(alpha_left,alpha_right,p):
    """Return (t exponent, log(1/t) exponent) for power-density endpoints."""
    p=F(p)
    a=max(F(alpha_left),F(alpha_right))
    if p<1 or min(F(alpha_left),F(alpha_right))<=-1:
        raise ValueError("need p>=1 and alpha_i>-1")
    b=1/(1+a)
    if p*(1-b)>1:
        return 1+p*b,0
    return p,int(p*(1-b)==1)


def sqrt_quantile_p4(r):
    """Exact endpoint impulse cost for q(u)=sqrt(u), p=4.

    Parameter r=sqrt(1-eps) is rational. Require 0<r<1, t=eps/(1+eps).
    """
    r=F(r)
    if not 0<r<1:
        raise ValueError("need 0<r<1")
    e=1-r*r
    t=e/(1+e)
    d=1-r
    z2=d*d/e
    return t,(1-t)*(e**3*(F(1,2)-z2/4+z2**3/12)+2*(d**5/5-d**6/6))


if __name__=="__main__":
    U,V=((0,1),),((1,1),)
    B=((0,1,F(1,2)),)
    print(flux_energy(B,U,V),mixture_cost(B,((F(1,2),F(1,2)),),U,V,F(1,100)))
