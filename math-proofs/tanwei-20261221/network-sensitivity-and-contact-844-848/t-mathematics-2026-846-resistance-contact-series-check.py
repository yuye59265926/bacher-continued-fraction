"""Cold replay #846, same-dir A369 with A368+A367."""
from fractions import Fraction as F
from runpy import run_path
from pathlib import Path
M=run_path(str(Path(__file__).with_name("t-tool-2026-resistance-contact-series.py")))
edges,w,T=M["five_point"]()
H=M["square_H"](T);base=tuple(T[i][i] for i in range(7))
affine=lambda v: tuple(-x for x in M["mv"](H,v))
rows=[
 ((0,0,0,0,0,-1,F(2,13)),2,F(171,338),F(0)),
 (affine((0,0,-1,0,0,1,0)),2,F(0),F(5,624)),
 (affine((0,-4,-6,5,3,1,0)),3,F(495,32),F(0)),
 (affine((0,0,-2,1,0,2,0)),3,F(0),F(135,4576))]
for k,j,x,y in rows:
    Q=M["contact"](T,w,[k],j+1)
    for q in range(j-1):
        assert Q[q][0][-1]==Q[q][1][-1]==0 and Q[q][2][-1]=="?"
    assert (Q[j-1][0][-1],Q[j-1][1][-1])==(x,y)
    assert Q[j-1][2][-1]==("+" if x else "-")
    for t in (F(1,2000),F(1,5000)):
        V=tuple(w[i]+sum(t**(h+1)*Q[h][0][i] for h in range(j)) for i in range(7))
        B=M["transfer"](5,edges,V)
        r=tuple(base[i]+t*k[i]-B[i][i] for i in range(7))
        for i in range(7):
            exact=sum(t**(h+1)*Q[h][1][i] for h in range(j))
            assert abs(r[i]-exact)<100000*t**(j+1)
        if x:
            assert V[-1]==x*t**j
        if y:
            assert V[-1]==0 and abs(r[-1]/t**j-y)<y/2
# Persistent true equality: global scaling exactly preserves both weak zero contacts.
Q=M["contact"](T,w,[base],5)
for i,(v,r,state) in enumerate(Q,1):
    assert v==tuple((-1)**i*t for t in w)
    assert r==(0,)*7 and state.endswith("??")
assert M["order_bound"](4,7,1)==390625
print("PASS: exact quadratic and cubic opposite contact decisions;",
      "8 rational residual rays; 5 persistent-equality orders")
