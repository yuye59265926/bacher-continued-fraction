"""#754 exact author replay (Python >=3.10, stdlib).
Adjacent A277 t-tool-2026-cut-quarter-rigidity.py and
A276 t-tool-2026-finite-cut-budget.py (attainment only).
"""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import comb
from pathlib import Path
from sys import modules


def local(name,f):
    if name in modules:
        return modules[name]
    spec=spec_from_file_location(name,Path(__file__).with_name(f))
    m=module_from_spec(spec)
    modules[name]=m
    spec.loader.exec_module(m)
    return m


T=local("a277","t-tool-2026-cut-quarter-rigidity.py")
Q=local("a276","t-tool-2026-finite-cut-budget.py")


def all_smaller():
    out=[]
    for n,N0 in ((16,127),(64,2047)):
        for N in range(1,N0):
            assert T.budget_gate(n,N).classification=="excluded"
        assert T.budget_gate(n,N0).classification=="OA required"
        assert T.power_four_candidates(n)==(N0,)
        out.append((n,N0-1))
    assert T.power_four_candidates(256)==tuple(range(32703,32768,16))
    return out


def projection_counterexample():
    n=64
    B=2032
    M=comb(n,2)
    K=M+1
    r=B-K
    support=tuple(s for s in range(0,n+1,2) if n-2-2*r<=s*s<=n-2+2*r)
    assert support==(6,8)
    x=F(2*M,n-6**2)
    assert x==144
    want=4*M*(r+1)
    actual=x*(6**2-n)**2
    assert (actual,want)==(112896,129024)
    g=T.oa_projection_probe(n,B)
    assert not g.possible and g.offdiag_absolute_inner_products==support
    assert T.oa_projection_probe(64,2048).possible
    extra=T.oa_projection_probe(256,32688)
    assert extra.complement_rank==47 and extra.offdiag_absolute_inner_products==(14,16,18)
    assert not extra.possible and "residual sphere" in extra.reason
    assert comb(49,3)+comb(48,2)==19552<32688
    return r,actual,want


def positive_and_scope():
    got=[]
    for n in (16,64):
        S=tuple(Q.cut_masks(n))
        assert Q.verify_even_moment(n,S,F(-1,len(S)))
        A=T.array_after_empty(n,S)
        assert len(set(A))==len(A) and A[-1]==0
        M=comb(n,2)
        r=len(A)-(M+1)
        for a in A[:5]:
            sv=tuple(n-2*(a^b).bit_count() for b in A if a!=b)
            assert all(abs(2+s*s-n)<=2*r for s in sv)
            assert sum(s*s-n for s in sv)==-2*M
            assert sum((s*s-n)**2 for s in sv)==4*M*(r+1)
        bad=list(S)
        bad[0]=bad[1]
        try:
            T.array_after_empty(n,bad)
        except ValueError:
            pass
        else:
            raise AssertionError("modified cut erroneously certified")
        got.append((len(S),len(A)))
    # All nonempty anchored cuts, then replicate: exact >1/4 but outside
    # the odd window, so adding only one empty row need not make an OA.
    S=tuple(s<<1 for s in range(1,16))*2
    assert Q.verify_even_moment(5,S,F(-1,15))
    assert (1-F(-1,15))/4==F(4,15)>F(1,4)
    assert T.budget_gate(5,len(S)).classification=="unclassified"
    return got


if __name__=="__main__":
    print("PASS all earlier budgets:",all_smaller())
    print("PASS 64-point OA rank/correlation contradiction:",projection_counterexample())
    print("PASS actual attainable schedules, OA conversion and controls:",positive_and_scope())
