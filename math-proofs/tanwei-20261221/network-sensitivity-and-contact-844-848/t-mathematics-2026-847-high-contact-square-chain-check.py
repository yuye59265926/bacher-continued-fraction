"""Cold replay #847. A370 independent; integration checks use A369 and its dependencies."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
get=lambda file:run_path(str(Path(__file__).with_name(file)))
A=get("t-tool-2026-high-contact-square-chain.py")
Q=get("t-tool-2026-resistance-contact-series.py")
cases=0
for k in range(2,8):
    for up in (True,False):
        d=A["design"](k,up)
        T=Q["transfer"](d["vertices"],d["edges"],d["weights"])
        n=len(T);e=n-1
        assert tuple(T[j][j] for j in range(n))==d["targets"]
        assert all(x>0 for x in d["weights"][:-1]) and d["weights"][-1]==0
        O=Q["contact"](T,d["weights"],[d["slope"]],k)
        for v,g,st in O[:-1]:
            assert v[e]==g[e]==0 and st[-1]=="?"
        H=Q["square_H"](T)
        G=Q["inv"]([r[:e] for r in H[:e]])
        sigma=H[e][e]-sum(a*b for a,b in zip(H[e][:e],Q["mv"](G,H[e][:e])))
        v,g,st=O[-1]
        assert sigma>0
        if up:
            assert v[e]==d["lead"]/sigma and g[e]==0 and st[-1]=="+"
        else:
            assert g[e]==-d["lead"] and v[e]==0 and st[-1]=="-"
        cases+=1
for k in (8,9,12,13,24):
    d=A["design"](k)
    b=d["modes"];q=d["q"];beta=d["beta"]
    assert beta**2==1+3*q*q
    for j in range(2,k):
        assert A["value"](A["numerator"](j),q)*sum(c*x**j for x,c,_,_ in b)==0
    assert sum(c*x**k for x,c,_,_ in b)!=0 and d["lead"]>0
    with localcontext() as ctx:
        ctx.prec=170
        lead=D(d["lead"].numerator)/D(d["lead"].denominator)
        er=[]
        for t in (D("0.00005"),D("0.000025")):
            r=A["mismatch"](d,t,165)/(lead*t**k)
            er.append(abs(r-1))
        assert er[1]<er[0]<D(".025")
print("PASS:",cases,"actual full-graph exact contact series;",
      "5 higher affine moment designs through order 24")
