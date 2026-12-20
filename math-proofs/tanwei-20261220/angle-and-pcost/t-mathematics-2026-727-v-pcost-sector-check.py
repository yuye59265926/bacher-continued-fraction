"""#727/A250 author replay, exact rationals."""
from pathlib import Path
from fractions import Fraction as F
import sys
if "v_pcost_sector" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-v-pcost-sector.py")
    spec=util.spec_from_file_location("v_pcost_sector",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from v_pcost_sector import even_p_bracket,swapped_atom_gap,RadialCDF,_leg_piece
count=0
for p,k in ((2,F(1,2)),(4,F(3,4))):
    a=F(1,2)**(p-1)
    for h in (F(1,20),F(1,4),F(1,2),F(3,4),F(5,4)):
        t=h/(2+h);x=min(F(1),2*h)
        J=F(1,2)**p*x**(p+1)/(p+1)+(1-x)*h**p
        cross=a*(x**(p+1)/(2*(p+1))+max(F(0),h-F(1,2)))
        for L in (F(2,3),F(1)):
            want=(1-t)*L**p*(J+cross)
            r=even_p_bracket([(0,0),(L,1)],p,k,[(L,t)],12,18)
            assert r["lo"]<=want<=r["hi"]
            if p==4 and h==F(1,4) and L==1:assert want==F(7,2880)
            count+=1
for p in (2,4,6,8,12):
    k=max(F(1,10),1-F(2,p))
    for u,v in ((F(1),F(2)),(F(72,73),F(1)),(F(1,4),F(11,12))):
        c=lambda u,v:(u*u+v*v-2*k*u*v)**(p//2)
        assert 2*c(u,v)>c(u,u)+c(v,v)
        count+=1
assert swapped_atom_gap(4,F(1,4),F(9,10),1,2)==F(81,80)
count+=1
for p,k in ((4,F(1,4)),(6,F(1,2)),(3,F(3,4))):
    try:even_p_bracket([(0,0),(1,1)],p,k,[(1,F(1,3))])
    except ValueError:count+=1
    else:raise AssertionError("unsupported sector accepted")
# Constant density stage: B(d)=d**p, also for nonphysical signed trial d.
for p in (2,4,6):
    K=RadialCDF([(0,0),(1,1)])
    for E,c in ((F(3,4),F(1,2)),(F(1,2),F(3,4)),(F(0),F(1))):
        assert _leg_piece(K,p,F(2,3),E,c)==(c-E)**p
        count+=1
print("OK:",count,"exact mirrored costs, sharp-edge diagonal, counterexample and signed trial checks")
