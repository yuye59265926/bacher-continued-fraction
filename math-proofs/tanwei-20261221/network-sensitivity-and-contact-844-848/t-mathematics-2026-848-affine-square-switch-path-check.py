"""Cold replay #848. A371 independent; base-graph integration uses A369 family."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from math import isqrt
get=lambda f:run_path(str(Path(__file__).with_name(f)))
A=get("t-tool-2026-affine-square-switch-path.py")
R=get("t-tool-2026-resistance-contact-series.py")

def root_box(s,bits):
    b=1<<bits
    k=isqrt((s.numerator*b*b)//s.denominator)
    return F(k,b),F(k+1,b)

def direct_margin(plan,t):
    # Re-evaluate all true nominal blocks using the edge target list.  The
    # huge cancellation after scaling is why we increase precision here too.
    E=plan["targets0"];K=plan["slopes"]
    li=[p+t*q for p,q in zip(E,K)]
    lo=hi=-li[-1]
    for i in range(0,len(li)-1,4):
        x=li[i]; y=li[i+3];p=x+y
        r,s=root_box(p*p+3*(x-y)**2,plan["bits"]+125)
        l,h=(p+r)/3,(p+s)/3
        if li[i]==li[i+1]:
            l,h=2*p-2*h,2*p-2*l
        lo+=l;hi+=h
    return lo,hi

checks=0
for n in (2,3,4,6,8,12):
    for first in (1,-1):
        p=A["design"](n,first)
        e=p["epsilon"];mu=p["mu"]
        assert p["vertices"]==6*n+1 and len(p["edges"])==8*n+1
        assert p["weights0"][-1]==0 and min(p["weights0"][:-1])>F(1,4)
        for t,s,(a,b) in zip(p["samples"],p["signs"],p["certificates"]):
            assert 0<t<p["T"] and A["sign_box"](p["coefficients"],t,p["bits"])==(a,b)
            l,h=direct_margin(p,t)
            assert (l>e/3 if s>0 else h<-e/3),(n,t,s,l,h)
            assert l<=e*b and h>=e*a
            checks+=1
        # Check the uniform perturbation bound used by the theorem.
        assert e*sum(abs(c) for c in p["coefficients"])*10<=mu/10
        assert all(x>=F(1,2) and x+p["T"]*w>=F(1,2)
                   for x,w in zip(p["targets0"],p["slopes"]))
        if n<=3:
            T=R["transfer"](p["vertices"],p["edges"],p["weights0"])
            assert tuple(T[j][j] for j in range(len(T)))==p["targets0"]
print("PASS:",checks,"exact alternating samples with independent block intervals;",
      "4 full rational baseline graphs")
