"""Cold replay for #855; only standalone A378 in the same directory."""
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

a=run_path(str(Path(__file__).with_name("t-tool-2026-compressed-two-phase-period.py")))
small=total=0
for b in range(5,13):
    c=a["rational_family"](b)
    T,d,m=(c[x] for x in ("period","d","m"))
    assert c["r"]==1 and gcd(m+1,d)==1
    assert a["check_window"](c,0,T)==2*(m+1)
    assert a["check_window"](c,-T,2*T)==4*(m+1)
    word=[a["is_retained"](c,i) for i in range(-T,3*T)]
    assert a["word_defect"](c,word)["bad"]<=2*d
    assert a["word_defect"](c,[False]*75)["bad"]==75
    near=[False]*(c["g"]+1)
    for i in (0,1,c["g"]-1,c["g"]):
        near[i]=True
    assert "violation" in a["word_defect"](c,near)
    for j in range(T):
        px,py=a["parent"](c,j); qx,qy=a["parent"](c,j+T)
        assert qx-px==T*c["h"] and qy==py
    small+=1; total+=3*T

for b in (5,11,19,29,64,128,256,512,1024):
    c=a["rational_family"](b); h,D,T=c["h"],c["D"],c["period"]
    assert h*h+D*D==9 and 0<h<1
    assert F(1<<b,50)<=c["m"]<=F(1<<b,6)
    assert F(1<<b,15)<=T<=1<<b
    assert max(x.bit_length() for z in (h,D,c["delta"]) for x in (z.numerator,z.denominator))<=32*b
    for j in (0,1,2,T//2,T-1,T+1,10**400+17):
        p=a["parent"](c,j); q=a["parent"](c,j+T)
        assert q[0]-p[0]==T*h and q[1]==p[1]
        assert a["check_window"](c,j-1,3)>=0

# General non-family radius, including g=2.
try:
    a["setup"](F(3,5),F(4,5))
except ValueError:
    pass
else:
    raise AssertionError("accepted critical radius below drift")
c=a["setup"](F(7,17),F(24,17))  # 7-24-25: 7 < 25/3
assert c["r"]==F(25,51) and c["g"]==4
assert a["check_window"](c,0,c["period"])==6
small_g=a["setup"](F(27,41),F(120,41))
assert (small_g["r"],small_g["g"])==(1,2)
assert a["check_window"](small_g,0,small_g["period"])==4

for n in range(1,13):
    for flags in product((0,1),repeat=n):
        ans=a["word_defect"](c,flags)
        if "violation" not in ans:
            assert sum(flags)<=ans["upper"]
print(f"PASS: {small} expanded exact periods, {total} true edge windows,"
      " 9 compressed bit scales through 1024, and all short binary words.")

