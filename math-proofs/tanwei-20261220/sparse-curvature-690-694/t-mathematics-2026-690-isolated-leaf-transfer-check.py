"""Exact author replay of #690/A213. Python stdlib only."""
from fractions import Fraction as F
from itertools import pairwise, product
try:
    import t_tool_2026_isolated_leaf_transfer as tool
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_isolated_leaf_transfer",
        Path(__file__).with_name("t-tool-2026-isolated-leaf-transfer.py"))
    tool=module_from_spec(spec)
    spec.loader.exec_module(tool)

def main():
    overlaps=critical=gaps=atoms=transfers=0
    d=F(1,8); c=F(3,8)
    for dep,rho in product((F(1,2),F(1),F(2)),(F(2,5),F(1,2),F(7,8))):
        radii=[rho**n for n in range(1,88)]
        rows=[]
        for r,s in pairwise(radii):
            if tool.arc_overlap(r,s,dep,d)<=0:
                continue
            (lo,hi),row=tool.arc_pair(r,s,dep,d)
            ul,uh,vl,vh=row
            assert tool.arc_floor(r,dep,d)<lo<hi<c*s<c*r
            assert tool.arc_floor(s,dep,d)<lo
            assert ul>uh>0 and vl>vh>0
            assert (vl-vh)/(ul-uh)<=r/s
            rows.append(row)
            overlaps+=1
        assert tool.transfer_product(rows) <= (1/rho)**len(rows)
    # No uniform ratio slack: convex-g theorem works with width ~12 r^3.
    rows=[]
    radii=[F(1,3**n+12) for n in range(2,52)]
    for r,s in pairwise(radii):
        assert s==r/(3*(1-8*r)) and s/r>F(1,3)
        assert tool.arc_overlap(r,s)==12*r**3/((1-8*r)*(1+4*r))>0
        _,row=tool.arc_pair(r,s)
        assert tool.transfer_factor(*row)<=r/s
        rows.append(row)
        critical+=1
    assert tool.transfer_product(rows)<=radii[0]/radii[-1]
    # Exactly critical and subcritical ratios have genuine physically invisible intervals.
    for rho in [F(1,3),F(1,4),F(1,7)]:
        dep=F(1)
        radii=[rho**n for n in range(2,29)]
        atom_a=[]; atom_b=[]
        for n,(r,s) in enumerate(pairwise(radii)):
            lo,hi=c*s,tool.arc_floor(r,dep,d)
            assert hi>lo
            if rho==F(1,3):
                assert hi-lo==r*r/(dep+4*r)
            a=(2*lo+hi)/3; b=(lo+2*hi)/3; wt=F(1,2**(n+3))
            atom_a.append((a,wt)); atom_b.append((b,wt))
            for k,R in enumerate(radii):
                L,U=tool.arc_floor(R,dep,d),c*R
                assert b<L or a>U
                gaps+=1
        def N(q,arr):
            return q+sum(w for s,w in arr if s<=q)
        for R in radii:
            L,U=tool.arc_floor(R,dep,d),c*R
            cuts=[L+(U-L)*F(j,9) for j in range(1,9)]
            for p,q in pairwise(cuts):
                a0,a1=tool.arc_g(p,R),tool.arc_g(q,R)
                assert N(q,atom_a)/a1-N(p,atom_a)/a0==N(q,atom_b)/a1-N(p,atom_b)/a0
                atoms+=1
        assert all(N((a+b)/2,atom_a)!=N((a+b)/2,atom_b)
                   for (a,_),(b,_) in zip(atom_a,atom_b))
    # Arbitrary algebraic two-level gauges test both signs of Delta A.
    sign=set()
    for um,up,vm,vp,k in product(range(3,9),range(1,4),range(2,8),range(1,4),
                                  [F(1,3),F(2,3),F(1),F(3,2),F(2)]):
        if not (um>up>0 and vm>=vp>0 and vm<=um and vp<=up):
            continue
        Flo,Fhi=vm-k*um,vp-k*up
        if 0<Flo<=Fhi or Fhi<=Flo<0 or Flo==Fhi==0:
            assert k<=tool.transfer_factor(um,up,vm,vp)
            sign.add((Flo>0)-(Flo<0))
            transfers+=1
    assert sign=={-1,0,1}
    # Kinked gauge (not convex): exact geometric coverage with only 2 leaves
    # in each overlap, secant-window upper estimate T<=1+O(r).
    kink=F(1,4); sstar=F(1,6); wrows=[]
    # g(s)=(s-d)^(-2)+1_(s<kink), with s_cut the exact inverse
    # for u=-1/(2r). For s_cut,kink in the first piece X=4-1/(s-d)-(kink-s),
    # choose an exact s_lo=d+r within the physical band and far left.
    g=lambda z:1/(z-d)**2+int(z<kink)
    for n in range(5,65):
        r=F(1,2**n); s=r/2; slo=d+r
        xlo=r*(4-1/(slo-d)-(kink-slo))
        assert -1<xlo<0 and slo<sstar<c/2
        row=(g(slo),g(sstar),g(2*slo),g(2*sstar))
        assert tool.transfer_factor(*row)<=1/(1-g(sstar)/g(slo))
        wrows.append(row)
    assert tool.transfer_product(wrows)>0
    print(f"uniform overlaps={overlaps}; near-critical convex overlaps={critical}; "
          f"invisible-gap comparisons={gaps}; exact equal mixed increments={atoms}; "
          f"abstract transfer tests={transfers}; kink overlaps={len(wrows)}")

if __name__=="__main__":
    main()
