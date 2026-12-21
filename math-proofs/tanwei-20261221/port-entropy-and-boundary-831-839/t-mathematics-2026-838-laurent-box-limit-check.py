"""Cold replay of #838. A361 and A360 with its A359 dependency beside this file."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
get=lambda n:run_path(str(Path(__file__).with_name(n)))
A=get("t-tool-2026-laurent-box-limit.py")
B=get("t-tool-2026-port-stress-flag.py")
verts=A["limit_vertices"]

V=verts(2,[[{-1:1},{-1:-1}]])
assert set(V)=={(q,q,r) for q in (0,1) for r in (-1,0,1)}
V=verts(2,[[{-1:1},{-1:-1}],[{-2:1},{-2:-1}]])
assert set(V)=={(q,q,0,r) for q in (0,1) for r in (-1,0,1)}
V=verts(3,[[{-1:1},{-1:-1},0],[0,{-1:1},{-1:-1}],
           [{-2:1},{-2:-2},{-2:1}]])
assert all(x==y==z and a==b and 0<=x<=1 and -1<=a<=1 and -1<=c<=1
           for x,y,z,a,b,c in V)
assert all((x,x,x,a,a,c) in V for x in (0,1) for a in (-1,1) for c in (-1,1))
# Valid on one side only: positive t selects the sign before evaluation at zero.
V=verts(1,[[{-1:F(-3,2),0:1}]])
assert set(V)=={(F(0),F(0)),(F(0),F(-1))}
# Check a genuinely noninteger exact rational corner.
V=verts(2,[[{0:2},{0:3}]])
assert set(V)=={(0,0,0),(F(1,2),0,1),(0,F(1,3),1)}

with localcontext() as cx:
    cx.prec=85
    x,y,z,C=A["cycle_profile"](80)
    assert abs(y*y/x-D(5)/4)<D("1e-74")
    assert abs(2*z*z/y-D(1)/2)<D("1e-74")
    n,P,E=B["square_example"]()
    assert B["stress_flag"](n,P,E)["slope"]==F(9,4)
    errors=[]
    Dq=lambda r:D(r.numerator)/D(r.denominator)
    for bits in (5,10,20,36,65):
        delta=F(1,1<<(4*bits))
        t0=1<<(4*bits);t1=1<<(2*bits);t2=1<<bits
        fixed=(F(x)*t0,)*2+(F(y)*t1,)*4+(F(z)*t2,)*3
        det,pen=B["evaluate"](n,P,E,fixed,delta=delta)
        f=Dq(det/F(1<<(9*bits))).ln()-Dq(pen)
        errors.append(abs(f-C))
    assert all(a>b for a,b in zip(errors,errors[1:]))
    assert errors[-1]<D("1e-15")
print("PASS: 5 exact Laurent-limit controls; 5 true cyclic trial windows; final error",
      format(errors[-1],".4E"))
