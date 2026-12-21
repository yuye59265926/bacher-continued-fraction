"""Author cold replay #871. A394/A391/A390/A389/A387 beside script."""
from fractions import Fraction as Q
from pathlib import Path
import random,runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-subquadratic-lp-layout.py")))
build,place,slack,add,sub,mul,dot=(A[q] for q in
    ("build","place","unit_slack","plus","minus","scale","dot"))
r=random.Random(119)
NC=NE=NH=0
for k,n,M in ((2,2,1),(3,2,4)):
    d=build(k,n,M);Y=d["Y"];L=d["leaf"];J=d["spine"]
    P=d["targets"];T=d["base_targets"];X=Y|T
    F=d["dual"]|{(v,w):mul(-1,d["load"][v]) for v,w in L.items()}
    Z={v:mul(d["s"],p) for v,p in Y.items()}|P
    W=0
    for (v,w),g in F.items():
        a=sub(X[w],X[v]);assert slack(a)==0 and dot(g,a)==1
        W+=dot(g,sub(Z[w],Z[v]))
    assert (W-len(F)*(1+d["t"]/2)).sign()>0
    for i in range(5):
        U={v:Q(r.randint(-10,10),13) if v in Y else Q(0) for v in X}
        H,E=A["scalar_hardy_certificate"](d,U)
        # Strong identity behind Hardy: exact signed work, no appeal to a
        # single coordinate-wise graph Laplacian.
        J0=sum((U[w]**2-U[v]**2)*dot(g,add(X[v],X[w])) for (v,w),g in F.items())
        assert (J0+H).sign()==0 and H<=512*E
        NH+=1
    for S in ([],list(P)[:M],r.sample(list(P),M)):
        z=place(d,S);NC+=1
        assert set(z)==set(X)
        for u in S:assert z[u]==P[u]
        for (v,w) in d["edges"]:
            assert slack(sub(z[w],z[v]))>0;NE+=1
q=A["R"]
assert (2*q**3+3*q*q+3*q-1).sign()==0 and q.sign()==1
assert (q-q.inv().inv()).sign()==0
try:
    f=A["F0"]
    A["project"]([(f,1),(A["negate"](f),1)])
except ValueError:pass
else:raise AssertionError("impossible projection system accepted")
print("%d physical L_(3/2) layouts; %d true unit edges; %d exact weighted Hardy identities, field and bad-projection controls."%(NC,NE,NH))
