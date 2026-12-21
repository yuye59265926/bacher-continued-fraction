"""Author replay for #739/A262. Run with the original tool beside this file."""
import importlib.util
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import sys

NAME="monge_endpoint_grid"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(NAME,
        Path(__file__).with_name("t-tool-2026-monge-endpoint-grid.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from monge_endpoint_grid import (actual_worst,analyze_grid,cost_from_increments,
    endpoint_optimum,monge_increments)


def comp(n,k):
    if k==1:
        yield (n,)
    else:
        for z in range(n+1):
            for a in comp(n-z,k-1):
                yield (z,)+a


def direct_min(c,iss,itt):
    """All integer transportation tables, no Monge pairing algorithm."""
    if len(iss)==1:
        return sum(x*y for x,y in zip(c[0],itt))
    return min(sum(x*y for x,y in zip(c[0],row))+
        direct_min(c[1:],iss[1:],tuple(v-u for u,v in zip(row,itt)))
        for row in comp(iss[0],len(itt)) if all(u<=v for u,v in zip(row,itt)))


def report_control(c):
    z=analyze_grid(c)
    assert z.monge
    if z.endpoints:
        return
    w=z.witness
    l,u,r=w.targets
    for ys in (w.targets,range(l,r+1)):
        assert actual_worst(c,w.source_alpha,w.source_beta,ys)[0]==w.full_value
        assert endpoint_optimum(c,w.source_alpha,w.source_beta,ys)[0]==w.endpoint_value
    assert w.gap>0


def run():
    a=cost_from_increments([[2,1],[1,2]])
    w=analyze_grid(a).witness
    assert w.targets==(0,1,2) and w.gap==F(1,2)
    assert w.source_beta==(0,1,0)
    report_control(a)

    # Adjacent 2x2 signs alone miss this zero-column bridge.
    increments=[[2,0,1],[1,0,2]]
    assert all(increments[0][j]*increments[1][j+1]==
               increments[0][j+1]*increments[1][j] for j in (0,1))
    b=cost_from_increments(increments)
    assert analyze_grid(b).witness.targets==(0,1,3)
    report_control(b)

    c=cost_from_increments([[0,1,2,3],[3,2,0,0]])
    assert analyze_grid(c).endpoints
    assert analyze_grid(cost_from_increments([[0,0],[0,0]])).endpoints
    assert analyze_grid([[1,2,3]]).endpoints
    assert analyze_grid([[2],[1],[0]]).endpoints
    assert analyze_grid([[0,0],[0,1]]).negative_increment==(0,0)

    # Analytic nontranslation example and its opposite, same physical grid.
    x=[F(-1,2),F(0),F(1,2)]
    for sign,expect in [(1,True),(-1,False)]:
        c1=[[(-u*v)+sign*u*u*v*v/4 for v in x] for u in x]
        assert analyze_grid(c1).endpoints is expect
        report_control(c1)

    for d0 in product(range(3),repeat=6):
        d=(d0[:3],d0[3:])
        p=cost_from_increments(d)
        assert monge_increments(p)==d
        expect=all(d[0][i]*d[1][j]<=d[0][j]*d[1][i]
                   for i in range(3) for j in range(i+1,3))
        assert analyze_grid(p).endpoints is expect
        report_control(p)
        transpose=cost_from_increments(tuple(zip(*d)))
        assert analyze_grid(transpose).endpoints is expect
        report_control(transpose)

    rng=Random(739)
    for z in range(35):
        p=list(a if z%2 else c)
        s,t=rng.choice(list(comp(3,len(p)))),rng.choice(list(comp(3,len(p))))
        aa,bb=tuple(F(v,3) for v in s),tuple(F(v,3) for v in t)
        v,mu=actual_worst(p,aa,bb)
        assert all((3*u).denominator==1 for u in mu)
        direct=max((direct_min(p,s,h)-direct_min(p,t,h))/3
                   for h in comp(3,len(p[0])))
        dense=tuple(int(3*u) for u in mu)
        assert direct==v==(direct_min(p,s,dense)-direct_min(p,t,dense))/3
        if analyze_grid(p).endpoints:
            assert endpoint_optimum(p,aa,bb)[0]==v

    for _ in range(45):
        m,n=rng.randint(3,6),rng.randint(3,7)
        row_scale=[rng.randint(0,3) for i in range(m-1)]
        col_scale=[rng.randint(0,3) for j in range(n-1)]
        d=[[F(row_scale[i]*col_scale[j],2**(i*j)) for j in range(n-1)]
           for i in range(m-1)]
        p=cost_from_increments(d)
        assert analyze_grid(p).endpoints
        ar=[rng.randint(1,5) for i in range(m)]
        br=[rng.randint(1,5) for i in range(m)]
        alpha=[F(t,sum(ar)) for t in ar]
        beta=[F(t,sum(br)) for t in br]
        ys=[j for j in range(n) if rng.randrange(2)] or [0]
        assert actual_worst(p,alpha,beta,ys)[0]==endpoint_optimum(p,alpha,beta,ys)[0]

if __name__=="__main__":
    run()
    print("#739 / A262: 729 exhaustive ternary increment grids and their transposes, zero-column bridge,")
    print("35 direct integer-flow cases and 45 anti-TP2 positive/sparse controls passed.")
