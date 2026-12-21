"""Finite-b true fixed-leaf failure probes with adaptive layer lengths.
Standard library only. Each dyadic control is fixed before taking its step;
output is a real layered-tree profile in ratio form, not a stochastic sample.
"""
from fractions import Fraction as Q
from math import isqrt


def _down(x,bits):
    s=1<<bits
    return Q(x.numerator*s//x.denominator,s)


def _up(x,bits):return -_down(-x,bits)


def _sqrt(a,bits,up=False):
    s=1<<bits;k=isqrt(a.numerator*s*s//a.denominator);p=Q(k,s)
    return Q(k+1,s) if up and p*p!=a else p


def zconst(b):
    if type(b) is not int or b<2:raise ValueError("finite integer b>=2")
    return Q(b+1,2*(b-1))


def _step(b,q,h,x,y,t,u,bits):
    A=(1-h)**2/b;C=(4*h-2*h*h)/b
    t,u=max(Q(0),_down(A*t+C,bits)),min(Q(2),_up(A*u+C,bits))
    l=((1-h)*x+h)**2-(b-1)*u/q
    v=((1-h)*y+h)**2-(b-1)*t/q
    if v<0:return "no",None
    x,y=_sqrt(max(Q(0),l),bits),min(Q(1),_sqrt(v,bits,True))
    return "uncertain" if l<0 else "yes",(x,y,t,u)


def verify(b,q,controls,bits=72):
    """Check fixed rationals h_k=a_k/S_k, giving a true failure index."""
    zconst(b);q=Q(q);H=tuple(map(Q,controls))
    if q<=0 or not H or H[0]!=1 or any(not 0<h<1 for h in H[1:]):
        raise ValueError("positive multiplier, h1=1 and remaining h strictly in (0,1)")
    S=(Q(0),Q(0),Q(2),Q(2));unc=False
    for k,h in enumerate(H,1):
        c,S=_step(b,q,h,*S,bits)
        if c=="no":return "no",k
        unc|=c=="uncertain"
    return ("uncertain" if unc else "yes"),None


def synthesize(b,delta,M=Q(3,2),maxdepth=30000,bits=72):
    """Round the feedback control, then certify each actual fixed step.

    Returns ('no', k, q, controls) only for a certified failing profile.
    If uncertified at maxdepth, status is 'survived' or 'uncertain'.
    """
    P=zconst(b);d,M=Q(delta),Q(M)
    if d<=0 or M<=0 or d*(1+2*M*M)>=2*P or type(maxdepth) is not int or maxdepth<1:
        raise ValueError("positive small delta, positive cap and depth required")
    q=8/(1+2*d);S=(Q(0),Q(0),Q(2),Q(2));H=[];cut=d*M*M
    for k in range(1,maxdepth+1):
        x,y,t,u=S
        w=(x*x+y*y-(t+u)/q)/2-Q(1,4)
        h=Q(1) if k==1 else _down((d+2*min(w*w,cut))/(2*P),max(32,bits-12))
        if not h:raise ValueError("increase bits for positive dyadic control")
        H.append(h)
        c,S=_step(b,q,h,*S,bits)
        if c!="yes":return c,k,q,tuple(H)
    return "survived",maxdepth,q,tuple(H)


def lengths(controls):
    """Decode h to literal positive lengths; prefer compressed h at high H."""
    H=tuple(map(Q,controls))
    if not H or H[0]!=1 or any(not 0<h<1 for h in H[1:]):raise ValueError("bad controls")
    A=[Q(1)];s=Q(1)
    for h in H[1:]:
        a=s*h/(1-h);A.append(a);s+=a
    return tuple(A)
