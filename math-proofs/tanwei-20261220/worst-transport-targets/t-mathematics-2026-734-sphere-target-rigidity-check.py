"""#734/A257 exact replay."""
from fractions import Fraction as F
from pathlib import Path
import sys
if "sphere_target_rigidity" not in sys.modules:
    from importlib import util
    p=Path(__file__).with_name("t-tool-2026-sphere-target-rigidity.py")
    spec=util.spec_from_file_location("sphere_target_rigidity",p)
    m=util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
from sphere_target_rigidity import verify_sphere_gap,centered_three_atom_case
count=0
q=verify_sphere_gap(*centered_three_atom_case(2),ideal_lower=F(6,5))
assert q["ball_contrast"]==F(2,3) and q["sphere_gap_at_least"]==F(6,125)
assert q["disjoint_rectangles"] and q["anchor_lipschitz_squared"]==10
count+=1
for d in (2,3,4,6,8):
    A,B,Y,G,free,rec=centered_three_atom_case(d)
    assert all(sum(w*a[k] for a,w in A)==sum(w*b[k] for b,w in B) for k in range(d))
    cert=verify_sphere_gap(A,B,Y,G,free,rec)
    assert cert["sphere_gap_at_least"]>0
    count+=1
for row in (
    (*centered_three_atom_case(2),F(13,10)),
    (*centered_three_atom_case(2)[:-1],[(0,1,0),(0,1,0)],None),
):
    try:verify_sphere_gap(*row)
    except ValueError:count+=1
    else:raise AssertionError("false rigidity certificate accepted")
print("OK:",count,"saddle, exact plane gap, higher sphere and rejection certificates")
