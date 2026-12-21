"""Author replay #744 / A267; place original tool beside this file."""
from fractions import Fraction as F
import importlib.util
from itertools import permutations
from math import prod
from pathlib import Path
from random import Random
import sys

NAME="exit_lumping_minimax"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(NAME,
        Path(__file__).with_name("t-tool-2026-exit-lumping-minimax.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from exit_lumping_minimax import (distortion,exit_block,exterior_trial,optimal_center,
    rational_representative)


def check_cycle(rows):
    k=len(rows[0])
    D=[[max(x[i]/x[j] for x in rows) for j in range(k)] for i in range(k)]
    c=optimal_center(rows)
    for j in range(1,k+1):
        for p in permutations(range(k),j):
            u=prod(D[v][w] for v,w in zip(p,p[1:]+p[:1]))
            assert u**c.degree<=c.radicand**j
    p=c.critical_closed_walk
    assert p[0]==p[-1] and len(p)==c.degree+1
    assert prod(D[i][j] for i,j in zip(p,p[1:]))==c.radicand
    for i,(a,e) in enumerate(c.unnormalized):
        for j,(b,f) in enumerate(c.unnormalized):
            assert (D[i][j]*b/a)**c.degree*c.radicand**f<=c.radicand**(e+1)
    return c


def run():
    block=exit_block([["1/2","1/2"],["1/3","2/3"]],["1/4","1/5"])
    assert block.exit_rows==((F(4,7),F(3,7)),(F(5,14),F(9,14)))
    assert block.reference==(F(5,11),F(6,11))
    assert distortion(block.exit_rows,block.reference)==F(8,5)
    corr=check_cycle(block.exit_rows)
    assert (corr.radicand,corr.degree)==(F(12,5),2)
    assert rational_representative(block.exit_rows,"3/2") is None
    q=rational_representative(block.exit_rows,"31/20")
    assert distortion(block.exit_rows,q)<=F(31,20)<F(8,5)

    Q=[[F(1,2),F(1,2),0],[0,F(1,2),F(1,2)],[F(1,2),0,F(1,2)]]
    block=exit_block(Q,["1/2"]*3)
    assert block.exit_rows==tuple(tuple(F(v,7) for v in r)
                                  for r in ((4,2,1),(1,4,2),(2,1,4)))
    corr=check_cycle(block.exit_rows)
    assert corr.degree==3 and corr.radicand==64
    assert rational_representative(block.exit_rows,4)==(F(1,3),)*3
    assert rational_representative(block.exit_rows,"3999/1000") is None
    assert max(max(row[i]/row[j] for row in block.exit_rows)*
               max(row[j]/row[i] for row in block.exit_rows)
               for i in range(3) for j in range(i+1,3))==8
    p,r=exterior_trial(block.exit_rows,block.reference,0,0,2,"1/1000")
    assert p/r==F(1001,251) and F(398,100)<p/r<4
    assert F(158,10)<(p/r)**2<16  # two copies in series approach the product

    # One leak location => exact lump.
    q=exit_block([[0,1],[F(1,2),F(1,2)]],[0,F(1,2)])
    assert q.exit_rows==((1,),(1,)) and q.commute_bound==0
    assert optimal_center(q.exit_rows).radicand==1

    rng=Random(744)
    for _ in range(90):
        n=rng.randint(2,5)
        R=[[rng.randint(1,10) for j in range(n)] for i in range(n)]
        Q=[[F(x,sum(row)) for x in row] for row in R]
        choose=[rng.randrange(5) for i in range(n)]
        if not any(choose):
            choose[0]=1
        s=[Q[i][i]*F(z,10) for i,z in enumerate(choose)]
        m=exit_block(Q,s)
        ctr=check_cycle(m.exit_rows)
        for x,row in enumerate(m.exit_rows):
            assert sum(row)==1
            for j,u in enumerate(m.leak_indices):
                lhs=row[j]
                rhs=sum((Q[x][v]-(s[x] if x==v else 0))*m.exit_rows[v][j]
                         for v in range(n))+(s[x] if x==u else 0)
                assert lhs==rhs
                assert abs(lhs/m.reference[j]-1)<=m.coordinate_bounds[x]<=m.commute_bound
        par=distortion(m.exit_rows,m.reference)
        assert ctr.accepts(par)
        assert rational_representative(m.exit_rows,par) is not None
        if m.commute_bound<1:
            assert par<=(1+m.commute_bound)/(1-m.commute_bound)

if __name__=="__main__":
    run()
    print("#744 / A267: cycle length three is decisive; stationary center can lose;")
    print("90 exact killed-chain, commute and enumerated cycle checks passed.")
