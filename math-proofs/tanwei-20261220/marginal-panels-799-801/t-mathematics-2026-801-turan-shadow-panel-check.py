"""Author cold replay #801/A324, Python standard library."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-turan-shadow-panel.py")))
cover=A["balanced_cover"]
count=A["balanced_count"]
cert=A["four_panel_certificate"]
iw=A["independent_witness"]

def positive_polynomials():
    checked=0
    for residue,start in ((0,8),(1,8),(2,7)):
        expected=((92,228,108,18),(126,258,114,18),(8,192,102,18))[residue]
        def f(j):
            n=3*(start+j)+residue
            return (n+2)*(n-2)*(n-3)-12*count(n)-4*(n-1)*(n-4)
        D=[f(i) for i in range(4)]
        B=[]
        while D:
            B.append(D[0])
            D=[b-a for a,b in zip(D,D[1:])]
        assert tuple(B)==expected,(residue,B)
        assert all(i>0 for i in B)
        for j in range(33):
            assert f(j)==sum(B[i]*comb(j,i) for i in range(4))
            n=3*(start+j)+residue
            assert comb(n-2,3)>count(n)
            checked+=1
    return checked


def true_controls():
    pcts=[]
    for n in range(4,7):
        p,q,E=A["tiny_exact"](n,4)
        assert (p,q)=={4:(1,2),5:(3,3),6:(6,6)}[n]
        pcts.append((p,q))
    for n in (6,7,8,10,23,24,25,28,36):
        H=cover(n)
        assert len(H)==count(n) and iw(n,4,H) is None
        if n>=6:
            assert cert(n,H)["kind"]=="valid"
    H={(0,1,2)}
    assert cert(4,H)=={"kind":"shadow isolated","active":(0,1,2,3),"vertex":3,"triple":(0,1,2)}
    assert cert(4,())["kind"]=="no live triple"
    for n in (23,24,31):
        G=cover(n-1)
        x=n-1
        Y=set(range(n-4,n-1))
        E=(G|frozenset((a,b,x) for a,b in combinations(range(n-4),2)) |
              frozenset(e for e in combinations(range(n-1),3) if len(set(e)&Y)>=2))
        assert iw(n,4,E) is None and cert(n,E)["kind"]=="shadow isolated"
        G1,U=A["strict_gap_step"](n,E)
        assert U["kind"]=="strict step" and len(G1)<len(E) and iw(n,4,G1) is None
        G2,log=A["repair_four"](n,E)
        assert len(G2)<=len(E) and cert(n,G2)["shadow_min_degree"]==n-1
        assert len(G2)==count(n)
        G3,L=A["repair_four"](n,G2)
        assert G2==G3 and not L
    n=12
    left=set(range(6))
    H={e for e in combinations(range(n),3) if len(left.intersection(e)) in (0,3)}
    assert iw(n,5,H) is None
    assert min(map(len,A["shadow"](n,H)))==5
    J=A["star_complete"](n,H)
    assert iw(n,5,J) is None
    assert min(map(len,A["shadow"](n,J)))==n-1
    assert len(J)-len(H)<=comb(n-1,2)
    delta,threshold=A["ma_zhao_five_live_gain"]()
    assert delta==F(2097869217461,4166606100000000000000000000000000)
    assert F(3,threshold)<delta<=F(3,threshold-1) and threshold<6*10**21
    return pcts


if __name__=="__main__":
    K=positive_polynomials()
    p=true_controls()
    print("PASS #801/A324:",K,"finite-difference threshold checks;",
          p,"exact tiny (cover,panel) optima; 9 Turan covers; 3 strict real clone histories;",
          "a real missing-shadow collision and a 5-live star transfer with the exact paper-gain arithmetic.")
