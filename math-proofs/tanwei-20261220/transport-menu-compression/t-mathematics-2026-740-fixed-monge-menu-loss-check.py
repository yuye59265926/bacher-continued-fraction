"""Author replay for #740/A263; run beside the original tool file."""
import importlib.util
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from pathlib import Path
from random import Random
import sys

NAME="fixed_monge_menu_loss"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(NAME,
        Path(__file__).with_name("t-tool-2026-fixed-monge-menu-loss.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from fixed_monge_menu_loss import (conditioned_loss_bound,exact_worst_loss,
    fixed_menu_zero,noise_interval)


def cost_from_d(d):
    m,n=len(d)+1,len(d[0])+1
    return [[-sum(d[r][s] for r in range(i) for s in range(j))
             for j in range(n)] for i in range(m)]


def exhaustive_pairs(c,ys):
    m=len(c)
    l,r=ys[0],ys[-1]
    maxv=F(0)
    def fd(a,b,y):
        return c[a][y]-c[b][y]-c[a][l]+c[b][l]
    for a in range(m):
        for b in range(a+1,m):
            u=fd(a,b,r)
            for d0 in range(b,m):
                for d in range(d0+1,m):
                    v=fd(d0,d,r)
                    if u and v:
                        for y in ys:
                            maxv=max(maxv,(v*fd(a,b,y)-u*fd(d0,d,y))/(u+v))
    return maxv


def quant(q,t):
    tot=F(0)
    for i,w in enumerate(q):
        tot+=w
        if t<tot:
            return i
    raise ValueError("quantile index was not located")


def brute_chain(c,aa,bb,ys):
    # Independent common rank partition, exhaustive assignment of quantile cells.
    ts={F(0),F(1)}
    for ary in (aa,bb):
        v=F(0)
        for w in ary:
            v+=w
            ts.add(v)
    ts=sorted(ts)
    cells=[(quant(aa,(l+r)/2),quant(bb,(l+r)/2),r-l)
           for l,r in zip(ts,ts[1:])]
    return max(sum(w*(c[a][j]-c[b][j]) for (a,b,w),j in zip(cells,q))
        for q in combinations_with_replacement(ys,len(cells)))


def check_witness(c,result):
    if result.gap:
        ys=result.allowed
        assert brute_chain(c,result.alpha,result.beta,ys)==result.interval_value
        assert brute_chain(c,result.alpha,result.beta,(ys[0],ys[-1]))==result.endpoint_value
        assert sum(result.alpha)==sum(result.beta)==1


def run():
    c=cost_from_d([[1,4,5],[4,1,5]])
    assert fixed_menu_zero(c)
    assert exact_worst_loss(c).gap==0
    assert not fixed_menu_zero(c,[1,2,3])
    p=exact_worst_loss(c,[1,2,3])
    assert p.gap==1
    check_witness(c,p)

    c=cost_from_d([[2,1],[2,1],[1,2],[1,2]])
    p=exact_worst_loss(c)
    assert p.gap==1 and p.source_intervals==((0,2),(2,4))
    check_witness(c,p)
    assert max(exact_worst_loss(cost_from_d([a,b])).gap
        for a,b in product([[2,1],[1,2]],repeat=2))==F(1,2)
    assert conditioned_loss_bound(c,p.alpha,p.beta)==(p.gap,p.endpoint_value)

    # Monge on restricted columns only; unused middle row cost can be arbitrary.
    c=[[0,0,0,0],[0,-2,63,-3],[0,-3,-87,-6]]
    p=exact_worst_loss(c,[0,1,3])
    assert p.gap==F(1,2)
    check_witness(c,p)
    try:
        exact_worst_loss(c)
    except ValueError:
        pass
    else:
        raise AssertionError("expected rejection on the full non-Monge table")

    assert noise_interval("1/2","1/10")== (F(1,10),F(9,10))
    assert noise_interval(0,1)==(0,4)

    # Random exact grids: exhaust all ordered pairs of source intervals.
    rng=Random(740)
    for _ in range(125):
        m,n=rng.randint(3,7),rng.randint(3,6)
        d=[[F(rng.randint(0,11),rng.randint(1,6)) for _ in range(n-1)]
           for _ in range(m-1)]
        c=cost_from_d(d)
        base_r=[F(rng.randint(-5,5),7) for _ in range(m)]
        base_s=[F(rng.randint(-5,5),11) for _ in range(n)]
        c=[[F(c[i][j])+base_r[i]+base_s[j] for j in range(n)] for i in range(m)]
        ys=tuple(sorted(rng.sample(range(n),rng.randint(2,n))))
        result=exact_worst_loss(c,ys)
        assert result.gap==exhaustive_pairs(c,ys)
        assert fixed_menu_zero(c,ys)==(result.gap==0)
        check_witness(c,result)
        for _ in range(4):
            ra,rb=[rng.randint(0,4) for _ in range(m)],[rng.randint(0,4) for _ in range(m)]
            if not sum(ra) or not sum(rb):
                continue
            a,b=[F(q,sum(ra)) for q in ra],[F(q,sum(rb)) for q in rb]
            bound,endpt=conditioned_loss_bound(c,a,b,ys)
            assert endpt==brute_chain(c,a,b,(ys[0],ys[-1]))
            gap=brute_chain(c,a,b,ys)-endpt
            assert 0<=gap<=bound<=result.gap

if __name__=="__main__":
    run()
    print("#740 / A263: fixed-vs-universal control, aggregate-only sharp witness,")
    print("125 rational menu brute pair replays and up to 500 checked source-specific bounds.")
