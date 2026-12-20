"""Exact author replay for #715/A238, standard library only."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import sys
try:
    import t_tool_2026_diffuse_relay as t
except ModuleNotFoundError:
    name="t_tool_2026_diffuse_relay"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-diffuse-relay.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def original(t0,p,two):
    """Independent piecewise-affine integration, permits moving jump."""
    cuts={F(0),F(1),t0,1-t0}
    if two:
        cuts.update(((1-t0)/2,(1+t0)/2))
    cuts=sorted(cuts)
    z=F(0)
    for a,b in zip(cuts,cuts[1:]):
        q=(a+b)/2
        if q<t0:
            A=B=F(0)
        else:
            A=F(2 if two else 1)/(1-t0)
            B=-A*t0+(1 if two and q>(1+t0)/2 else 0)
        if q>1-t0:
            C=F(0)
            D=F(3 if two else 1)
        else:
            C=F(2 if two else 1)/(1-t0)
            D=F(1 if two and q>(1-t0)/2 else 0)
        g,h=C-A,D-B
        u,v=g*a+h,g*b+h
        if g:
            z+=(v**(p+1)-u**(p+1))/(g*(p+1))
        else:
            z+=(b-a)*u**p
    return z


def main():
    n=0
    for p in range(1,7):
        for j in range(1,100):
            s=F(j,100)
            x=t.uniform_interval(s,p)
            assert x==original(s,p,False)
            if p==1:
                assert x==s
            n+=1
            if s<=F(1,3):
                y=t.two_intervals(s,p)
                assert y==original(s,p,True)
                if p==1:
                    assert y==3*s
                n+=1
    q=F(1,10000)
    for m in range(1,10):
        R=[((F(j,m+1),),q,2*q) for j in range(1,m+1)]
        P=[((0,),tuple(range(m)),(1,),1)]
        for p in range(1,5):
            g=t.bag_bound(R,P,q,p)
            assert g.largest_t==2*q/(1+2*q)
            assert g.at_t_upper>=t.uniform_interval(q,p)
            expected=2*(F(1,m+1)+q)**p+(m-1)*(F(1,m+1)+2*q)**p
            assert g.slope_upper==expected
    try:
        t.bag_bound(R,P,3*q)
    except ValueError:
        pass
    else:
        raise AssertionError("overfilled bag capacity")
    assert t.bottleneck_lower(F(1,5),F(1,3),F(2,3),0)==F(1,45)
    assert t.bottleneck_lower(F(1,5),F(1,3),F(2,3),F(1,3))==0
    assert t.two_intervals(q)>q and t.uniform_interval(q)<q*q*F(1001,1000)
    print("PASS",n,"exact original quantile comparisons, 36 bag certificates, "
          "capacity and bottleneck countercontrols")


if __name__=="__main__":
    main()
