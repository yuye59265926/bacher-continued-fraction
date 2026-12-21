"""Cold check for #857; only A380 in the same directory is used."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

a=run_path(str(Path(__file__).with_name("t-tool-2026-hidden-helly-simplex.py")))
cases=[
 (2,1,[]),
 (2,2,[(0,1)]),
 (2,6,[(i,i+1) for i in range(5)]),
 (2,7,[(0,1),(0,2),(1,3),(1,4),(2,5),(2,6)]),
 (2,10,[(0,1),(0,2),(0,3),(3,4),(4,5),(5,6),(5,7),(6,8),(6,9)]),
 (3,5,[(0,i) for i in range(1,5)]),
 (4,6,[(0,i) for i in range(1,6)]),
 (5,5,[(0,1),(0,2),(1,3),(3,4)]),
 (7,5,[(0,1),(0,2),(0,3),(3,4)]),
]
cnt=0
for d,k,edges in cases:
    for distinct in (True,False):
        x=a["build"](d,k,edges,distinct=distinct)
        assert a["verify"](x)
        if distinct:
            assert len(set(x["P"]))==len(x["P"])
        assert x["scale"]>1 and x["pair_before"]*x["scale"]**2<1
        assert len(x["shifts"])==(d-1)*k+2
        cnt+=len(x["shifts"])
assert all(a["budget"](1,k)==2 for k in range(15))
for d,k,edges in [(2,5,[(0,i) for i in range(1,5)]),
                  (3,4,[(0,1),(1,2),(2,0)])]:
    try:
        a["build"](d,k,edges)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted a topology outside the construction")
print(f"PASS: {2*len(cases)} sharp instances and {cnt} full exact one-leaf-deletion placements.")
