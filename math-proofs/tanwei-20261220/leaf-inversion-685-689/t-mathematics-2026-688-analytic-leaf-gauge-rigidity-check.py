"""Author replay #688; no numerical evidence used for the continuum proof."""
from fractions import Fraction as F
from math import log,isclose
from itertools import product
from pathlib import Path
import importlib.util
import sys
if "_a211" not in sys.modules:
    spec=importlib.util.spec_from_file_location("_a211",Path(__file__).with_name(
        "t-tool-2026-analytic-leaf-gauge-rigidity.py"))
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    sys.modules["_a211"]=m
A=sys.modules["_a211"]

ct=0
for n in range(2,8):
    rs=[F(100+j,100) for j in range(n)]
    qs=[F(30+j,100) for j in range(n)]
    for k in (1,2,3,4):
        assert A.matrix_rank([[A.positive_gauge(q,r,power=k) for q in qs] for r in rs])==n
        ct+=1
    assert A.matrix_rank([[A.zero_gauge(q,r) for q in qs] for r in rs])==2
    # Independent Euler-ODE check at exact rational arguments:
    # ((q*d/dq)+1)((q*d/dq)+2)(r^2/q^2+r/q)=0.
    for r,q in product(rs,qs):
        K=A.zero_gauge(q,r)
        D=-2*r*r/q**2-r/q
        DD=4*r*r/q**2+r/q
        assert DD+3*D+2*K==0

# Independent support-line check for the genuine zero-floor root.
# h'(inverse(s)) = beta(s); its compact arc has nonnegative coordinates
# and stays inside the standard simplex, genuine e_x contributes no
# slope at the tested negative x. Verify the supporting inequality.
def tangent(s):
    x=2-float(1/s)+log(float(2*s))
    b=1/(s**-2+s**-1)
    return float(b),float(s)-float(b)*x
for q in (F(1,300),F(1,20),F(1,7),F(1,4),F(1,3),F(49,100)):
    for r in (F(1),F(9,7)):
        z=q
        s=q/r
        x,G=A.zero_roof_inverse(z,r)
        b,c=tangent(s)
        assert 0<=b<=1 and 0<=c and b+c<1
        assert isclose(b*x+c*float(r),float(q),rel_tol=2e-12)
        assert isclose(b,float(1/G),rel_tol=2e-14)
        for j in range(1,129):
            a,b=tangent(F(j,256))
            assert a*x+b*float(r)<=float(q)+1e-12

Nc=0
for r in [1+F(i,120) for i in range(61)]:
    q=[F(i,120) for i in (30,32,35,37,40)]
    N=lambda s:A.zero_finite_models(s)[0]
    M=lambda s:A.zero_finite_models(s)[1]
    for u,v in zip(q,q[1:]):
        observed=A.true_difference(A.zero_gauge,r,u,v,N)
        trial=A.zero_finite_reweight(r)*A.true_difference(A.zero_gauge,r,u,v,M)
        assert observed==trial and observed>0
        Nc+=1

scales=A.sparse_shift_examples(F(1,2),6)
for j,(r,s,t) in enumerate(scales):
    # x(r/2)=2-2/r+log(r) <= -1/r for r<=1/2
    assert 2-1/r<=0
    for k,(R,S,T) in enumerate(scales):
        assert (s<R*R/2 and t<R*R/2) if j>=k else (s>R/2 and t>R/2)
    assert 0<s<t<r*r/2
print(f"#688: {ct} exact independent moving-endpoint ranks and 6 zero-floor rank/ODE checks,")
print(f"{Nc} exact indistinguishable finite-window differences, physical arc and sparse gaps pass")
