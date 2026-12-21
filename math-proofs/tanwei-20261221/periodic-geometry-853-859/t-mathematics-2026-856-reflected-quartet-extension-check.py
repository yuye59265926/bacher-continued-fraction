"""Cold replay for #856. Only A379 in the same directory is needed."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path

a=run_path(str(Path(__file__).with_name("t-tool-2026-reflected-quartet-lens.py")))
L=F(27,23); d=a["sharp"]()
assert a["admissible"](d) and a["minimum_interval"](d,100)[0]<L
assert a["minimum_interval"](d,100)[1]-L<F(1,2**99)
assert a["witness"](d,L)==((F(40,69),F(-10,69)),(F(121,69),F(-10,69)))
assert not a["feasible"](d,L-F(1,10**30))
assert L*L>F(4,3)>F(33,25)
for j in range(4):
    x,y=a["proper_triple"](j)
    val=[a["square"](d,x,y)]+[a["square"](d,p,x if i<2 else y)
                              for i,p in enumerate(a["leaves"](d)) if i!=j]
    assert max(val)==F(33,25)

# Ordinary rational physical coordinates, no nontrivial metric coefficient.
D=a["model"](F(1,3),F(47,50),F(7,3),1)
assert a["admissible"](D) and not a["feasible"](D,F(117,100))
assert a["witness"](D,L)

# Polynomial identity (degree <=4 on both sides): exact five-point verification.
for x in (F(0),F(1,4),F(1,3),F(1,2),F(1)):
    assert 800*x*x*(1-x*x)-(-4+54*x-46*x*x)**2 == -4*(3*x-1)**2*(81*x*x-84*x+4)

# Verify exact boundary placement for many reflected two-disk configurations.
count=0
for j in range(51):
    u=F(j,50)
    for s in (F(1),F(9,10),F(3,5)):
        b=F(1) if u<1 else F(0)
        weight=1-u*u if u<1 else F(1)
        for t in (F(0),F(1,5),F(1),F(3),F(10)):
            q=(2+t)**2-4*s*s*weight*b*b
            D2=F(isqrt((q*10**12).numerator//(q*10**12).denominator),10**6)
            H=min(2+t-2*s*u,D2)
            g=a["model"](s*u,s*b,H,t,weight)
            assert a["admissible"](g) and a["witness"](g,L) is not None
            count+=1
print(f"PASS: exact 27/23 saturation, four proper restrictions, ordinary rational"
      f" countercontrol, polynomial identity and {count} reflected witnesses.")
