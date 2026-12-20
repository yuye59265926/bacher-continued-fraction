"""Author replay #682, Python stdlib and A205 under its original name."""
from fractions import Fraction as F
from functools import reduce
from math import factorial,exp,pi,isclose,log,sin,sqrt
from pathlib import Path
from random import Random
import importlib.util
import sys
if "_a205" not in sys.modules:
    s=importlib.util.spec_from_file_location("_a205",Path(__file__).with_name(
        "t-tool-2026-regular-variation-shell-tangents.py"))
    m=importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    sys.modules["_a205"]=m
A=sys.modules["_a205"]

rng=Random(682)
for d in (2,3,4,5):
    for case in range(13):
        k=1+case%d
        V=[[(F(rng.randrange(8),5),F(rng.randrange(6),7)) for _ in range(4)] for _ in range(k)]
        ans=A.simplex_atomic_shell(d,V)
        # Independent distribution-function formula, not enumeration of max.
        for s in [F(-1,2),*(F(i,10) for i in range(16))]:
            cum=reduce(lambda a,b:a*b,(sum(w for t,w in M if t<=s) for M in V),F(1,factorial(d)))
            assert sum(w for t,w in ans.items() if t<=s)==cum

# Exact dyadic exponent-zero at R_n=2 t_n. At z=(1/2,1/2),
# persistent scaled support, vanishing true mass, ball limit 1/2.
for n in (2,8,32,128,512):
    R=F(1,2**(n-1))
    w=F(1,n*(n+1))
    assert w/2/A.dyadic_cumulative(R)==F(n-1,2*n*(n+1))
    t_cut_proxy=R*F(2,3)
    # Same interval as R/sqrt(2); compare squares without float.
    assert (R/2)**2<R**2/2<R**2
    mass=A.dyadic_cumulative(t_cut_proxy)/2/A.dyadic_cumulative(R)
    assert mass==F(n-1,2*n)
    for lam in (F(1,3),F(1),F(7,3)):
        if n>=8:
            u=A.dyadic_cumulative(R*lam)/A.dyadic_cumulative(R)
            assert abs(u-1)<=F(2,n-3)
assert F(511,1024)>F(49,100)

# Purely atomic, index-one cumulative ratios; nearby holes shrink.
for n in (17,100,1000,10000):
    R=F(1,n)
    for s in (F(1,3),F(2,3),F(1),F(7,5)):
        r=A.harmonic_cumulative(R*s)/A.harmonic_cumulative(R)
        assert 0<=s-r<=s*s/n
    # A cutoff for open B_1 in the scaled two-coordinate ray is 1/sqrt(2).
    ratio=n*float(A.harmonic_cumulative(F(707106781,10**9*n)))/2
    assert abs(ratio-1/(2*sqrt(2)))<1/n

# Same true ball total up to R^2/2; differing phase mixture. Compute also
# with integral in a different coordinate u=-log(s), on [0,36].
def direct_phase(L):
    N=16384
    w=36/N
    return sum((.5+.25*sin(log(L+(j+.5)*w)))*exp(-(j+.5)*w)
               for j in range(N))*w
for n in (2,4,8):
    L1,L2=(exp(a+2*pi*n) for a in (pi/2,3*pi/2))
    g1,g2=(A.oscillatory_ray_fraction(L) for L in (L1,L2))
    assert abs(g1-.75)<1e-7 and abs(g2-.25)<1e-7
    for v,L in [(g1,L1),(g2,L2)]:
        assert abs(v-direct_phase(L))<1e-6
    # For a unit annular positive vertical test window [1/2,1], axial
    # mass normalized by R approaches half the mixture coefficient.
    half=lambda L:sum((.5+.25*sin(log(L-log(.5+(j+.5)/(2*1024)))))
                      for j in range(1024))/(2*1024)
    assert abs(half(L1)-F(3,8))<1e-7 and abs(half(L2)-F(1,8))<1e-7
assert isclose(A.oscillatory_ray_fraction(exp(pi/2+16*pi)),.75,abs_tol=1e-9)
print("#682: 52 exact atomic max-law tables; atomic index 0/1 and persistent")
print("support checks; 6 stable oscillatory cut subsequences and angle tests pass")
