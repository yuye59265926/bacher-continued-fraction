"""Cold replay for #839: A362, and A359 score cross-check."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
from random import Random
get=lambda p:run_path(str(Path(__file__).with_name(p)))
A=get("t-tool-2026-signed-power-chambers.py")
B=get("t-tool-2026-collective-port-face.py")
val=A["valuation"]
test=[(1,(2,0,0)),(-2,(1,1,0)),(1,(0,2,0)),(1,(3,0,0)),(-1,(0,0,1))]
positive=lambda s:s[0]>0
for a,c,answer in [
    ((1,2),(1,1),2),((2,1),(1,1),2),((1,1),(1,1),3),
    ((2,2),(3,3),6),((2,2),(3,1),4),((F(4,3),F(4,3)),(F(2,5),F(2,5)),4)]:
    assert val(a,c,[test],positive)[0]==answer
    assert A["threshold_signs"](a,c,answer,F(1,10**5),[test])==(1,)
# Exact support chamber for max(s1-s2,0); no fake positive from even powers.
P=[(1,(1,0,0)),(-1,(0,1,0)),(-1,(0,0,1))]
assert val((1,1),(1,1),[P],positive)[0] is None
assert val((2,1),(7,1),[P],positive)[0] is None
assert val((1,1),(8,1),[P],positive)[0]==1
assert A["threshold_signs"]((1,1),(8,1),1,7,[P])==(0,)
# Semialgebraic threshold of (s1+s2)/sqrt(s1*s2) can be polynomial for y>0.
Q=[(1,(2,0,0)),(2,(1,1,0)),(1,(0,2,0)),(-1,(1,1,2))]
assert val((F(1,3),F(5,3)),(1,1),[Q],positive)[0]==-F(2,3)

with localcontext() as cx:
    cx.prec=95
    toD=lambda z:D(z.numerator)/D(z.denominator)
    f0=A["mixed_profile"](1,0,90)[-1]
    f1=A["mixed_profile"](1,1,90)[-1]
    assert abs(f1-f0-(3*D(6).sqrt()/4).ln())<D("1e-86")
    rng=Random(839362)
    count=0
    gaps=[]
    for a,b in [(F(1,4),F(3,4)),(F(3,4),F(1,4)),(F(1,2),F(1,2))]:
        powers,p=A["mixed_powers"](a,b)
        for size in (10,44):
            n=8*size
            delta=F(1,1<<n)
            s,r=(F(1,1<<int(t*n)) for t in (a,b))
            G=A["mixed_gram"](s,r)
            det,pen,gap,w=A["mixed_bracket"](delta,s,r)
            assert B["score"](G,delta,w)==(det,pen)
            # Rational tangent data plus Decimal display of logs.
            hi=toD(det).ln()-toD(pen)+toD(gap)
            for j in range(5):
                w1=tuple(t*F(rng.randrange(5,16),10) for t in w)
                d1,c1=B["score"](G,delta,w1)
                assert toD(d1).ln()-toD(c1)<=hi
            peak=toD(det/F(1<<int(n*p))).ln()-toD(pen)
            if size==44:
                assert abs(peak-(f1 if a==b else f0))<D("1e-10")
                assert gap<F(1,10**10)
                gaps.append(float(gap))
            count+=1
print("PASS: 10 signed-threshold controls,",count,"exact finite mixed brackets;",
      "max final certified gap %.5g"%max(gaps))
