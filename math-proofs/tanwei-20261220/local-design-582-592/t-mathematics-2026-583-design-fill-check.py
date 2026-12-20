"""Author replay for #583; put beside design_fill.py."""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import comb
from design_fill import (design,lam,profile,cost,compile_tables,eval_tables,labeled_fano,
                         fano_minimum,plane_split,prime_plane_complements)


def verify(m,r,t,ps,w,B=None):
    a=design(m,r,t,w)
    C,missing=cost(ps,r,t,a)
    got,T=compile_tables(ps,r,t,a,B)
    assert C==got==sum(d for d,x,b in T.values())
    count=0
    for x in product((0,1),repeat=m):
        Y={i for i,a in enumerate(x) if a}
        assert eval_tables(t,T,Y)==profile(m,r,t,len(Y),B)>0
        for S,(d,w,b) in T.items():
            I=Y.intersection(S)
            v=w*sum((-1)**i*(comb(len(I),i) if i<=len(I) else 0)
                    for i in range(t+1))+sum(u for J,u in b.items() if all(j in I for j in J))
            assert v>=0
            if 1<=len(I)<=t:
                assert v==0
        count+=1
    return count


def main():
    ps=(1009,1013,1019,1021,1031,1033,1039)
    X=set(range(7))
    f=list(labeled_fano())
    assert len(f)==len(set(f))==30
    xor={tuple(sorted((a-1,b-1,(a^b)-1))) for a,b in combinations(range(1,8),2)}
    orb={tuple(sorted(tuple(sorted(s[i] for i in L)) for L in xor)) for s in permutations(range(7))}
    assert set(f)==orb
    out=fano_minimum(ps)
    assert out["global_certified"] and out["cases"]==30
    assert out["candidate"]==7690437193668 and out["larger_support_floor"]==8507276037464
    assert out["higher_order_cutoff"]==1096375199328173 and len(out["winners"])==1
    W={tuple(sorted(X-set(L))):F(1,7) for L in out["winners"][0]}
    n=verify(7,4,2,ps,W)
    print("30 complete Fano covers; unique exact core winner",out["candidate"])
    try:
        bad=W.copy()
        bad.pop(next(iter(bad)))
        design(7,4,2,{S:F(1,6) for S in bad})
    except ValueError:
        pass
    else:
        raise AssertionError("unbalanced weights accepted")
    # Nonuniform weighted t-design from mixtures, and a real t=3 control.
    W=B0={tuple(sorted(X-set(L))):F(1,21) for L in f[0]}
    for L in f[1]:
        S=tuple(sorted(X-set(L)))
        W[S]=W.get(S,0)+F(2,21)
    n+=verify(7,4,2,ps,W,F(1,3))
    P=(11,13,17,19,23,29,31,37)
    S=list(combinations(range(8),5))
    n+=verify(8,5,3,P,{J:F(1,len(S)) for J in S})
    print(n,"exact Boolean evaluations and local vanishing/positivity controls")
    for p,m in [(2,7),(3,13),(5,31)]:
        pts,w=prime_plane_complements(p)
        assert len(pts)==len(w)==m and min(w.values())==F(1,m)
    assert plane_split(ps,2)["separated"]
    print("three explicit finite-field plane controls and separated order-2 budgets")

if __name__=="__main__":
    main()
