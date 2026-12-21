"""Cold replay for #854; A377 is the only dependency."""
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from runpy import run_path

a=run_path(str(Path(__file__).with_name("t-tool-2026-planar-period-amplification.py")))
number=counts=0
for q in range(2,15):
    p,m=8*q,4*q+1
    assert m*m%p==1 and gcd(p,m)==1
    assert (F(m)-F(2,15))**2+F(16,9)<=(F(m)-F(1,50))**2
    assert F(8,9)<F(19,20)**2
    assert F(19,20)+F(1,100)<1-F(1,100*m)
    assert m+F(6,5)-F(1,50)-F(1,200)>(m+1)*(1+F(1,10*m))
    for z in (a["instance"](q),a["distinct_example"](q)):
        counts+=a["hard_core_checks"](z)
        a["witness_checks"](z,copies=2 if q<4 else 1)
        x,keep=a["anchored"](z)
        assert x[-1]==a["add"](x[0],a["mul"](p*m,z["v"]))
        mask=[(i-1)%m==0 for i in range(p*m)]
        for d in (p,m):
            if d==p:
                assert mask[d:]+mask[:d]!=mask
            else:
                for i in keep:
                    y=a["sub"](a["parent"](z,i,1),a["mul"](i,z["v"]))
                    j=i+d
                    yp=a["sub"](a["parent"](z,j,1),a["mul"](j,z["v"]))
                    assert y!=yp
        if z["v"]!=(0,0):
            assert len({y for _,y in z["C"]})==p
        number+=1
# Minimal base case: 16 input phases but 144 full geometric phases.
z=a["instance"](2)
assert (z["p"],z["m"],z["period"])==(16,9,144)
assert len(a["anchored"](z)[1])==16
assert F(1,z["p"])<F(1,z["m"])
print(f"PASS: {number} exact rational anchored layouts and {counts} hard-core checks;"
      " input period 16 versus exact 144 in the first case.")
