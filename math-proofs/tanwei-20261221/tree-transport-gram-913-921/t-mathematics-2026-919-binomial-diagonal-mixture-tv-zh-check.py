"""Author cold replay; requires A442 next to this script. Standard library."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-binomial-diagonal-mixture-tv.py"
def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))
    q, d, e = A['product'], A['tv'], A['dual']
    f = A['certify']; pair=A['finite_pair_gap']; T=A['quadratic_target']
    P=T(F(14,15),F(1,128))
    C=f(P,60); assert C is not None
    B=pair(P,F(4,15),60)
    assert C['closed_tv']==F(150114140062,306549096791)
    assert B['pair_tv']==F(21108778137431,38894857205625)
    assert B['gap_lb']>F(11,200)
    a=C['a']; assert a<(F(5,8))**4
    assert 1-C['delta']-F(803,2048)-B['pair_tv']==F(1905631,34560000)
    assert f(q(F(1,2),F(1,2))) is None  # boundary control, true error zero
    fail=(F(1,8),F(1,4),0,0,F(1,4),0,0,F(1,4),F(1,8))
    assert f(fail) is None  # off-diagonal condition cannot be silently accepted

    G=[F(k,24) for k in range(25)]
    tight=[(p,r) for p in G for r in G if e(q(p,r))==F(2,7)]
    assert tight==[(0,0),(F(1,2),F(1,2)),(1,1)]
    for p in G:
        for r in G:
            g=q(p,r)
            # Independent domain audit: direct three-cell polynomial.
            z=p*r; w=(1-p)*(1-r)
            assert e(g)==F(2,7)*(z*z+w*w)+4*z*w<=F(2,7)
            assert d(P,g)>=C['single_bounds'][0]

    # A rational open window (no exact sign-flip symmetry off diagonal).
    rng=Random(919); tests=Counter()
    for u in [F(j,64) for j in range(24,31)]:
        a=(1-u)**4
        for _ in range(15):
            off=[F(rng.randrange(51),20000) for _ in range(6)]
            c=1-2*a-sum(off)
            P=[a,0,0,0,c,0,0,0,a]
            for i,b in zip(A['OFF'],off): P[i]=b
            C=f(P,30); assert C is not None and C['contact']==(u,u)
            L,U=C['single_bounds']
            assert L==U==d(P,q(u,u))==d(P,q(1-u,1-u))
            assert C['closed_tv']==d(P,C['closed_mix'])
            for _ in range(20):
                p,r=rng.choice(G),rng.choice(G)
                assert d(P,q(p,r))>=L
                tests['single']+=1
                p2,r2=rng.choice(G),rng.choice(G)
                w=rng.choice(G)
                M=tuple(w*x+(1-w)*y for x,y in zip(q(p,r),q(p2,r2)))
                assert d(P,M)>=C['closed_tv']
                tests['mix']+=1
            tests['window']+=1
    print("author cold: 625 grid dual/single tests; "+str(dict(tests)))
    print("closed=150114140062/306549096791; interior pair=21108778137431/38894857205625")
    print("certified strict TV gap > 11/200; boundary and off-diagonal refusals verified")

if __name__=="__main__": main()
