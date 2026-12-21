"""Replay #737 / A260. Run with the tool's original file beside this file."""
import importlib.util
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
from random import Random
import sys

NAME = "endpoint_curvature"
if NAME not in sys.modules:
    source = Path(__file__).with_name("t-tool-2026-endpoint-curvature.py")
    spec = importlib.util.spec_from_file_location(NAME, source)
    module = importlib.util.module_from_spec(spec)
    sys.modules[NAME] = module
    spec.loader.exec_module(module)
from endpoint_curvature import (certify_curvature_window, certify_instance,
    endpoint_optimum, quantile_cells, two_cell_gap)

Q2=(0,0,1)
Q4=(0,0,0,0,1)
LOCAL=(0,0,F(1,2),0,F(1,12))

def value(h,x):
    return sum(c*x**i for i,c in enumerate(h))

def score(h,cells,ys):
    return sum(m*(value(h,y-a)-value(h,y-b)) for (a,b,m),y in zip(cells,ys))

def brute(h,cells,ys):
    return max(score(h,cells,z) for z in combinations_with_replacement(ys,len(cells)))

def checks():
    assert certify_curvature_window(Q2, -100, 73)
    assert certify_curvature_window(LOCAL, "-1", "1")
    assert not certify_curvature_window(LOCAL, "-2", "2")
    assert not certify_curvature_window(Q4, "1/2", "11/2")
    assert not certify_curvature_window((0,0,-1), -1, 1)

    a,b=(((F(-1,4),F(1,2)),(F(1,4),F(1,2))),
         ((F(-1,2),F(1,2)),(F(1,2),F(1,2))))
    assert endpoint_optimum(LOCAL,a,b,"-1/4","1/4") == (F(-97,3072),F(1,2))
    assert certify_instance(LOCAL,a,b,"-1/4","1/4")
    assert brute(LOCAL,quantile_cells(a,b),[F(i,20) for i in range(-5,6)]) == F(-97,3072)

    a,b=((((-2,F(1,2)),(2,F(1,2)))),
         (((-1,F(1,2)),(1,F(1,2)))))
    assert not certify_curvature_window(Q4,-3,3)
    assert certify_instance(Q4,a,b,-1,1,depth=1)
    assert endpoint_optimum(Q4,a,b,-1,1)[0] == 33
    assert brute(Q4,quantile_cells(a,b),[F(i,5) for i in range(-5,6)]) == 33

    witness=two_cell_gap(Q4,-2,1,1,"5/2","7/2","7/68",3)
    assert witness and witness.gap == F(9,4)
    assert witness.probe_value == F(417,17)
    assert witness.endpoint_value == F(1515,68)
    assert endpoint_optimum(Q4,witness.alpha,witness.beta,*witness.endpoints)[0] == witness.endpoint_value
    assert not certify_instance(Q4,witness.alpha,witness.beta,*witness.endpoints)
    assert witness.endpoint_derivatives[0] > 0 > witness.endpoint_derivatives[1]
    c=quantile_cells(witness.alpha,witness.beta)
    assert brute(Q4,c,[F(i,16) for i in range(40,57)]) == witness.probe_value
    auto=two_cell_gap(Q4,-2,1,1,"5/2","7/2")
    assert auto and auto.gap > 0
    assert not two_cell_gap(Q4,-2,1,1,"5/2","7/2","1/2",3)
    assert not two_cell_gap(Q2,-2,1,1,"5/2","7/2")

    # Quantile cells cross multiple source CDF breaks; no balanced-atom assumption.
    c=quantile_cells([(-3,"1/7"),(-2,"2/7"),(1,"4/7")],
                     [(-3,"1/3"),(2,"2/3")])
    assert [m for _,_,m in c] == [F(1,7),F(4,21),F(2,21),F(4,7)]
    assert endpoint_optimum((2,3),[(0,1)],[(1,1)],-10,10)[0] == 3
    assert certify_instance((2,3),[(0,1)],[(1,1)],-10,10)

    # Exact finite-grid sanity only, not a proof on continuous sets.
    rng=Random(737)
    for h in (Q2, LOCAL):
        for _ in range(40):
            a0,b0=rng.sample(range(-4,5),rng.randint(1,4)),rng.sample(range(-4,5),rng.randint(1,4))
            a=[(F(x,10),F(1,len(a0))) for x in a0]
            b=[(F(x,10),F(1,len(b0))) for x in b0]
            grid=[F(-2,5),F(-1,5),F(0),F(1,5),F(2,5)]
            assert certify_instance(h,a,b,grid[0],grid[-1])
            assert brute(h,quantile_cells(a,b),grid)==endpoint_optimum(h,a,b,grid[0],grid[-1])[0]

if __name__ == "__main__":
    checks()
    print("#737 / A260: local and data-dependent positive controls, exact quartic gap,")
    print("boundary/failure controls and 80 exhaustive finite-grid instances passed.")
