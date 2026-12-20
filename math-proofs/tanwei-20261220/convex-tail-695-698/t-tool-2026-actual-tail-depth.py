"""A218: exact depth brackets for a real convex-tail event.
Pminus(X) is a caller-certified strictly decreasing continuous P(-X)
with limit floor. Target bounds may enclose irrational cG. None denotes
an infinite upper bracket. The finite brackets do not decide a limsup.
"""
from fractions import Fraction as Q
from math import isqrt


def sqrt_bounds(v,base=10**12):
    v=Q(v)
    if v<0 or base<=0:
        raise ValueError("bad square-root enclosure")
    z=v*base**2
    n=isqrt(z.numerator//z.denominator)
    x=Q(n,base)
    return x,x if x*x==v else Q(n+1,base)


def event_target_bounds(w,t,r,c,p=1,base=10**12):
    w,t,r,c=map(Q,(w,t,r,c))
    if not (0<t<w and 0<r<w and c>0 and p in (1,2)):
        raise ValueError("need p=1 or 2 and two strict axis predecessors")
    v=(t/w)**p+(r/w)**p
    if p==1:
        return c*v,c*v
    a,b=sqrt_bounds(v,base)
    return c*a,c*b


def depth_bracket(Pminus,w,floor,target_lo,target_hi,steps=40,max_doublings=256):
    w,d,L,U=map(Q,(w,floor,target_lo,target_hi))
    c=Q(Pminus(Q(0)))
    if not (w>0 and 0<=d<c and L<=U and steps>=0 and max_doublings>=0):
        raise ValueError("invalid inversion bracket")
    if U<=d:
        return None,None

    def bracket(s):
        if s>=c:
            return Q(0),Q(0)
        if s<=d:
            return None,None
        a,b=Q(0),Q(1)
        for _ in range(max_doublings+1):
            if Pminus(b)<=s:
                break
            a,b=b,2*b
        else:
            return w*a,None
        for _ in range(steps):
            m=(a+b)/2
            v=Pminus(m)
            if v==s:
                return w*m,w*m
            if v>s:
                a=m
            else:
                b=m
        return w*a,w*b

    return bracket(U)[0],bracket(L)[1]


def event_sign(Pminus,w,t,r,c,delta,p=1):
    w,t,r,c,dep=map(Q,(w,t,r,c,delta))
    if not (0<t<w and 0<r<w and c>0 and dep>0 and p in (1,2)):
        raise ValueError("invalid physical or predecessor scales")
    u=Q(Pminus(dep/w))/c
    if 2*u**p>=1:
        raise ValueError("outside the certified lower-floor regime")
    val=(t/w)**p+(r/w)**p-u**p
    return (val>0)-(val<0)


if __name__=="__main__":
    Pminus=lambda X:Q(1,8)+Q(1,4)/(1+X)**2
    print("exact required physical depth:",depth_bracket(Pminus,Q(1,40),Q(1,8),Q(1,8)+Q(1,64),Q(1,8)+Q(1,64)))
