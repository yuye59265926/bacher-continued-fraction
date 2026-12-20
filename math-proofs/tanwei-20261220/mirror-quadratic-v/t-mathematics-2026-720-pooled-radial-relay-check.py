"""Author replay for TV #720 / A243. Run beside the hyphenated tool file."""
import math
import random
import sys
from fractions import Fraction as F
from pathlib import Path
if "pooled_radial_relay" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-pooled-radial-relay.py")
    spec=util.spec_from_file_location("pooled_radial_relay",p)
    m=util.module_from_spec(spec)
    sys.modules[spec.name]=m
    spec.loader.exec_module(m)
from pooled_radial_relay import RadialCDF, bracket_w2

def uniform_exact(k,t,L):
    if t<=(1-k)/(3-k):
        return L*L*(4*t*t/(1-t)-8*t**3/(3*(1-k)*(1-t)**2))
    return L*L*(2*(1-k)*t-(1-k)**2*(1-t)/3)

count=0
for L in (F(2,3),F(1),F(3)):
    for k in (F(1,7),F(1,2),F(6,7)):
        for t in (F(1,100), (1-k)/(3-k), F(5,7), F(19,20)):
            e=uniform_exact(k,t,L)
            r=bracket_w2([(0,0),(L,1)],k,t,16)
            assert r["lo"]<=e<=r["hi"]
            count+=1

# Two-density countercontrol: first rise, then fall of the pointwise obstacle.
# Check a rational enclosure of the analytical W2^2 and the actual pooling.
k,t=F(1,2),F(1,5)
knots=[(0,0),(F(1,2),F(3,4)),(1,1)]
K=RadialCDF(knots)
assert K.value(F(1,2))-K.value(F(1,4))==F(3,8)
assert K.value(1)-K.value(F(1,2))==F(1,4)
s0=F(math.isqrt(3*10**24),10**12); s1=s0+F(1,10**12)
assert s0*s0<3<s1*s1
exact_lo,exact_hi=F(17,90)-s1/45,F(17,90)-s0/45
previous=None
for n in (16,32,64,128):
    r=bracket_w2(knots,k,t,n)
    assert r["lo"]<=exact_lo<exact_hi<=r["hi"]
    assert r["profile"][n//2]==r["profile"][-1]
    assert abs(r["profile"][-1]-F(3,4)*(1-1/s0)) <= F(1,n)
    if previous is not None:
        assert r["error"]==previous/2
    previous=r["error"]
    count+=1

# Independent KKT of the finite objective (not continuous optimal transport):
# every prefix sum of derivatives must be nonpositive, and vanish at
# each strict rise, and at the end unless upper wall is tight.
def kkt(knots,k,t,n):
    K=RadialCDF(knots); q=min(F(1),2*t/(1-t))
    r=bracket_w2(knots,k,t,n)
    c,z=r["profile"],r["midpoints"]
    assert tuple(sorted(c))==c and 0<=c[0]<=c[-1]<=q
    S=F(0)
    for i,(u,C) in enumerate(zip(z,c)):
        S+=k*u-K.inv(K.value(u)-C)
        assert S<=0
        if (i<n-1 and c[i]<c[i+1]) or (i==n-1 and c[i]<q):
            assert S==0
rng=random.Random(720)
for j in range(24):
    w=[rng.randint(1,10) for _ in range(5)]
    pts=[(F(i,5),F(sum(w[:i]),sum(w))) for i in range(6)]
    kkt(pts,F(rng.randint(1,8),9),F(rng.randint(1,12),13),j+3)
    count+=1
for args in (([(0,0),(1,1)],0,F(1,5),8),
             ([(0,0),(F(1,2),0),(1,1)],F(1,2),F(1,5),8),
             ([(0,0),(1,1)],F(1,2),F(1,5),0)):
    try: bracket_w2(*args)
    except ValueError: count+=1
    else: raise AssertionError("unsupported example accepted")
print("OK:", count, "rational bracket / nonmonotone / discrete KKT / rejection checks")
print("analytic nonmonotone W2^2:", float((exact_lo+exact_hi)/2))
