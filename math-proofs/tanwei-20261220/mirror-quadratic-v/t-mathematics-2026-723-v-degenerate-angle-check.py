"""#723/A246 author replay with exact rationals."""
from fractions import Fraction as F
import sys
from pathlib import Path
if "v_degenerate_angle" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-v-degenerate-angle.py")
    spec=util.spec_from_file_location("v_degenerate_angle",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from v_degenerate_angle import power_bracket,logb
count=0
for s in (1,2,3,4,6):
    for k in (F(1,6),F(1,2),F(5,6)):
        for h in (F(1),F(3,2)):
            t=h/(2+h);q=1-k**s
            # Here C(u)=q*u**s for 0<=u<1, with cross atom h-q at 1.
            J=q+F(s,s+1)*(k**(s+1)-1)
            exact=(1-t)*(2*J/(s+2)+(1-k)*(h-2*q/(s+2)))
            rr=power_bracket(1,s,s,s,k,t,[(1,1)])
            assert rr["lo"]<=exact<=rr["hi"]
            if s==1: assert rr["lo"]==rr["hi"]==exact
            count+=1
# Nontrivial h << 1-k << 1: rational asymptotic comparison for s>2.
for s in (3,4,6):
    exact=F(s*s,s*s-4)
    for j in (6,9,12):
        r=F(1,2**j); eps=r; h=s*r**(s+1);t=h/(2+h)
        z=power_bracket(1,s,s,s,1-eps,t,[(1,1)])
        scale=(1-t)*h*h*r**(2-s)/s
        assert z["lo"]<=z["hi"]
        assert F(94,100)*exact<z["lo"]/scale<z["hi"]/scale<F(106,100)*exact
        count+=1
for j in (10,14,18):
    r=F(1,2**j); eps=r;h=2*r**3;t=h/(2+h)
    q=power_bracket(1,2,2,2,1-eps,t,[(1,1)])
    a,b=logb(eps/h)
    scale=(1-t)*h*h/4
    assert q["lo"]<=q["hi"]
    assert F(9,10)*b<q["lo"]/scale<q["hi"]/scale<F(6,5)*a
    count+=1
# Tool handles non-endpoint and common apex atoms, and broad comparisons.
for A in ([(F(1,2),1)],[(0,F(1,2)),(1,F(1,2))],[(0,1)]):
    r=power_bracket(1,2,F(3,2),F(5,2),F(31,32),F(1,512),A)
    assert 0<=r["lo"]<=r["hi"]
    if A==[(0,1)]:assert r["lo"]==r["hi"]==0
    count+=1
for args in ((1,1,2,3,F(1,2),F(1,2),[(1,1)]),
             (1,2,1,3,F(1,4),F(1,2),[(1,1)]),
             (1,2,2,2,F(7,8),F(1,2),[(1,F(1,2))])):
    try:power_bracket(*args)
    except ValueError:count+=1
    else:raise AssertionError("invalid scientific assumptions accepted")
print("OK:",count,"exact prior truths, power/log scaling and rejection checks")
