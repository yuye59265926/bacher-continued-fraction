"""Author replay #741 / A264; two original tool files beside this checker."""
from decimal import Decimal,localcontext
from fractions import Fraction as F
import importlib.util
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from random import Random
import sys

NAME="tp2_menu_compression"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(NAME,
        Path(__file__).with_name("t-tool-2026-tp2-menu-compression.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from tp2_menu_compression import MenuDesigner,tp2_monge
from fixed_monge_menu_loss import exact_worst_loss


def from_d(d):
    return [[-sum(d[r][s] for r in range(i) for s in range(j))
             for j in range(len(d[0])+1)] for i in range(len(d)+1)]


def brute_chain(c,aa,bb,ys):
    def rank(q,t):
        v=F(0)
        for i,w in enumerate(q):
            v+=w
            if t<v:
                return i
    brk={F(0),F(1)}
    for q in (aa,bb):
        v=F(0)
        for w in q:
            v+=w
            brk.add(v)
    brk=sorted(brk)
    cells=[(rank(aa,(a+b)/2),rank(bb,(a+b)/2),b-a) for a,b in zip(brk,brk[1:])]
    return max(sum(w*(c[i][z]-c[j][z]) for (i,j,w),z in zip(cells,zz))
               for zz in combinations_with_replacement(ys,len(cells)))


def test_witness(d,result):
    w=result.witness
    if w is not None:
        assert w.gap==result.loss
        assert brute_chain(d.c,w.alpha,w.beta,d.ys)==w.interval_value
        assert brute_chain(d.c,w.alpha,w.beta,result.retained)==w.endpoint_value


def check_closed_form():
    # High-precision check of the explicit mesh formula, not its proof.
    with localcontext() as ctx:
        ctx.prec=75
        for k in (1,2,3,7,16,31,64):
            n=Decimal(k)
            e=1/(12*n*n+4*n*(8*n*n+1).sqrt())
            points=[((1+e).sqrt()+2*i*e.sqrt())**2-e-1 for i in range(k+1)]
            assert abs(points[0])<Decimal("1e-70")
            assert abs(points[-1]-1)<Decimal("1e-70")
            for a,b in zip(points,points[1:]):
                assert abs((b-a)**2/(8*(2+a+b))-e)<Decimal("1e-70")


def run():
    check_closed_form()
    assert MenuDesigner([[0]]).exact_count(1).loss==0
    assert MenuDesigner([[4,2,9]]).greedy(0).retained==(0,2)

    # The local-max equality fails outside ordinary TP2, despite Monge.
    backfire=from_d([[1,4,5],[4,1,5]])
    assert not tp2_monge(backfire)
    assert exact_worst_loss(backfire).gap==0  # even extreme-only loss is zero
    assert exact_worst_loss(backfire,[1,2,3]).gap==1

    # For this polynomial exact *continuous* local loss is w^2/(8*(2+a+b)).
    ys=[F(i,16) for i in range(17)]
    c=[[-x*y-x*x*y*y/4 for y in ys] for x in (0,1,2)]
    designer=MenuDesigner(c)
    grid_case=designer.certify([0,16])
    assert grid_case.loss==F(1,24)  # exact midpoint on the full menu
    assert MenuDesigner(c,[0,4,8,12,16]).exact_count(3).retained==(0,8,16)

    rng=Random(741)
    num=0
    for _ in range(45):
        m,n=rng.randint(3,5),rng.randint(3,7)
        rr=[rng.randint(0,4) for _ in range(m-1)]
        cc=[rng.randint(0,3) for _ in range(n-1)]
        d=MenuDesigner(from_d([[rr[i]*cc[j]*2**(i*j) for j in range(n-1)]
                                 for i in range(m-1)]))
        subs=[]
        for k in range(2,n+1):
            values=[d.certify((0,)+js+(n-1,)) for js in combinations(range(1,n-1),k-2)]
            optimum=d.exact_count(k)
            assert min(v.loss for v in values)==optimum.loss
            test_witness(d,optimum)
            subs.extend(values)
        eps=F(rng.randint(0,30),3)
        g=d.greedy(eps)
        assert g.loss<=eps
        assert len(g.retained)==min(len(s.retained) for s in subs if s.loss<=eps)
        test_witness(d,g)
        for _ in range(4):
            aa=[rng.randint(1,5) for _ in range(m)]
            bb=[rng.randint(1,5) for _ in range(m)]
            aa,bb=[F(x,sum(aa)) for x in aa],[F(x,sum(bb)) for x in bb]
            s=rng.choice(subs)
            actual=brute_chain(d.c,aa,bb,d.ys)-brute_chain(d.c,aa,bb,s.retained)
            assert 0<=actual<=s.loss
            num+=1
    print(f"#741 / A264: exact positive/sparse menu counts, non-TP2 control, {num}")
    print("finite source checks and high-precision closed form node checks passed.")

if __name__=="__main__":
    run()
