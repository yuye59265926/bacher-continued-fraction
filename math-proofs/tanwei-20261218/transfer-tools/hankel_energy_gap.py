#!/usr/bin/env python3
"""Certified Hankel obstruction for the conditional-iid kinetic problem, #494.

JSON: law descriptor, nodes (nonnegative rational squared frequencies),
coefficients (real rational witness). Built-ins: arcsine, uniform,
arcsine_sum, laplace, symmetric_atoms, gaussian_mixture. Only arcsine with
standard radius 1 is the circle model of #488, where energy/8 is the cost.
No finite positive test on an arbitrary law certifies a Gaussian mixture.
"""
import json
import sys
from fractions import Fraction as F
from math import isqrt


def rat(x):
    if type(x) not in (str,int,F): raise ValueError("exact rational required")
    return F(x)


def hull(a,b): return min(a,b),max(a,b)


def round_pair(a,b,d=19):
    Q=10**d
    x,y=a*Q,b*Q
    return F(x.numerator//x.denominator,Q),F(-((-y.numerator)//y.denominator),Q)


def root(x):
    if x<0: raise ValueError("negative root")
    Q=10**19
    b=x*Q*Q
    t=isqrt(b.numerator//b.denominator)
    a=F(t,Q)
    return a,a if a*a==x else F(t+1,Q)


def pis():
    def a(q):
        v=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(32)),F(0))
        return v,v+F(1,65*q**65)
    a0,a1=a(5);b0,b1=a(239)
    return round_pair(16*a0-4*b1,16*a1-4*b0)


def series(x,kind,order):
    # x is squared oscillatory argument, or positive exponent for exp(-x).
    if x<0: raise ValueError("negative argument squared/exponent")
    if kind=="exp" and x>1:
        z=x;k=0
        while z>1: z/=2;k+=1
        a,b=series(z,"exp",order)
        for _ in range(k):a,b=round_pair(a*a,b*b,32)
        return a,b
    def ratio(k):
        if kind=="arcsine": return x/(4*k*k)
        if kind=="uniform": return x/((2*k)*(2*k+1))
        if kind=="cos": return x/((2*k)*(2*k-1))
        return x/k
    if ratio(order+2)>1:
        raise ValueError("increase truncation order")
    y=t=F(1)
    for k in range(1,order+1):
        t*=-ratio(k)
        y+=t
    a,b=hull(y,y-t*ratio(order+1))
    return max(F(0) if kind=="exp" else F(-1),a),min(F(1),b)


def mul(A,B):
    p=[x*y for x in A for y in B]
    return min(p),max(p)


def law_model(law,order):
    mode=law["kind"]
    if mode in ("arcsine","uniform","laplace"):
        r=rat(law.get("radius",1))
        if r<0:raise ValueError("negative scale")
        if mode=="laplace":
            return lambda x:(F(1)/(1+r*r*x),)*2,2*r*r,True
        return lambda x:series(r*r*x,mode,order),r*r/(2 if mode=="arcsine" else 3),r==0
    if mode=="arcsine_sum":
        rr=tuple(map(rat,law["radii"]))
        if any(r<0 for r in rr): raise ValueError("negative radius")
        def phi(x):
            p=(F(1),F(1))
            for r in rr:p=mul(p,series(r*r*x,"arcsine",order))
            return p
        return phi,sum((r*r/2 for r in rr),F(0)),not any(rr)
    if mode in ("symmetric_atoms","gaussian_mixture"):
        values=[(rat(r),rat(w)) for r,w in law["terms"]]
        if any(r<0 or w<0 for r,w in values) or sum(w for r,w in values)!=1:
            raise ValueError("nonnegative radii/variances and probability weights required")
        def phi(x):
            a=b=F(0)
            for r,w in values:
                p,q=series(r*r*x if mode=="symmetric_atoms" else r*x/2,
                           "cos" if mode=="symmetric_atoms" else "exp",order)
                a+=w*p;b+=w*q
            return a,b
        var=sum((w*(r*r if mode=="symmetric_atoms" else r) for r,w in values),F(0))
        return phi,var,mode=="gaussian_mixture" or not var
    raise ValueError("unknown marginal law kind")


def verify(spec):
    order=spec.get("order",60)
    if type(order) is not int or not 1<=order<=1000:
        raise ValueError("positive supported truncation order required")
    ph,var,known=law_model(spec["law"],order)
    cache={}
    def phi(x):
        if x not in cache:cache[x]=ph(x)
        return cache[x]
    a=list(map(rat,spec["nodes"]))
    c=list(map(rat,spec["coefficients"]))
    if not a or len(a)!=len(c) or any(x<0 for x in a):
        raise ValueError("equal nonempty witness sizes and nonnegative nodes required")
    p,P=pis()
    QL=QU=L=F(0)
    for x,u in zip(a,c):
        for y,v in zip(a,c):
            s=x+y
            f,g=phi(s)
            lo,hi=hull(u*v*f,u*v*g)
            QL+=lo;QU+=hi
    d=F(0)
    if QU<0:
        for x,u in zip(a,c):
            for y,v in zip(a,c):
                if x and y and u and v:
                    S=(1-phi(4*(x+y))[0])/2
                    L+=abs(u*v)*root(2/p)[1]*root(root(x*y)[1])[1]*root(S)[1]
        M=sum((abs(u)*root(x)[1] for x,u in zip(a,c)),F(0))**2/p
        h=10**12
        while L*F(h,10**12)+M*F(h,10**12)**2 < -QU:h*=2
        a0=0
        while a0+1<h:
            m=(a0+h)//2
            v=F(m,10**12)
            if L*v+M*v*v < -QU:a0=m
            else:h=m
        d=F(a0,10**12)
    def low(x): return str(round_pair(x,x,14)[0])
    def high(x): return str(round_pair(x,x,14)[1])
    ans={"kernel_quad_lower":low(QL),"kernel_quad_upper":high(QU),
         "kinetic_excess_lower":low(d*d),"kinetic_total_lower":low(p*p*var/4+d*d),
         "gaussian_mixture_by_input":known,"negative_witness":QU<0}
    if QU<0:
        C=2*var*sum((abs(u)*root(x)[1] for x,u in zip(a,c)),F(0))**2
        threshold=C/(-QU)
        ans["finite_clique_saturation_excluded_from_n"]=max(3,threshold.numerator//threshold.denominator+1)
    if spec["law"]["kind"]=="arcsine" and rat(spec["law"].get("radius",1))==1:
        ans["arc_circle_per_edge_lower"]=low((p*p*var/4+d*d)/8)
    return ans


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps({"law":{"kind":"arcsine_sum","radii":["1/2","1/2"]},
                          "nodes":[0,"13/2"],"coefficients":["-2/5",1]}))
    elif len(sys.argv)==1:
        print(json.dumps(verify(json.load(sys.stdin))))
    else: raise SystemExit("usage: hankel_energy_gap.py [--example]")


if __name__=="__main__":
    main()
