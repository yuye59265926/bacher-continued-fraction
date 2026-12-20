"""#726/A249 author replay, exact input and bounds."""
from fractions import Fraction as F
from pathlib import Path
import sys
if "v_one_sided_degeneracy" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-v-one-sided-degeneracy.py")
    spec=util.spec_from_file_location("v_one_sided_degeneracy",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from v_one_sided_degeneracy import (one_side_core,mixed_bracket,orientation_bracket,
                                    side_brackets,core_bracket)
count=0
for s in (3,4,5,9):
    for a in (s,F(s,3)):
        L=one_side_core(s,a,48)
        D=one_side_core(s,a,12)
        assert 0<D[0]<=L[0]<=L[1]<=D[1]
        # If the other side is progressively collapsed, whole K -> one-side.
        R=core_bracket(s,a,a*2**(6*s),48)
        assert R[0]<=F(11,10)*L[1] and R[1]>=L[0]
        count+=1
for deep,shallow in ((3,2),(4,1),(4,2),(5,3),(6,4)):
    o=orientation_bracket(10,F(1,2),deep,deep,shallow,F(64,9),
                          left_inverse_integral=F(1),subdiv=48)
    assert o["deep_left"][1][0]>0
    assert o["deep_right_at_deep_scale"]==(0,0)
    assert o["deep_right_next"][1][0]>0
    if shallow==2:assert o["deep_right_next"]==("h^2 log(1/h)",(F(9,128),)*2)
    count+=1
# Right-only strongest order and atom at that site give zero leading energy.
x=mixed_bracket(3,[(F(1,2),2,4,4,4,0,1)],grid=48)
assert x["lo"]==x["hi"]==0 and x["side_coefficients"][0][0]==(0,0)
count+=1
# Inserting a shallower site is completely invisible to this leading problem.
A=[(F(1,2),4,6,2,3,F(1,2),F(1,4)),(F(3,4),2,3,4,5,F(3,4),0)]
B=[(F(1,4),2,2,2,2,0,F(1,2))]+A
assert mixed_bracket(2,A,grid=48)==mixed_bracket(2,B,grid=48)
count+=1
# Bilateral case uses the same contact coefficient intervals.
x=mixed_bracket(1,[(F(1,2),4,4,4,4,0,F(1,4))],grid=48)
assert x["side_coefficients"]==(side_brackets(4,4,4,32),)
count+=1
for bad in ([(F(1,2),2,1,2,1,0,1)],[(F(1,2),4,1,2,1,F(3,4),F(1,2))]):
    try:mixed_bracket(1,bad)
    except ValueError:count+=1
    else:raise AssertionError("invalid model accepted")
print("OK:",count,"one-sided beta bounds, order filtering, and orientation certificates")
