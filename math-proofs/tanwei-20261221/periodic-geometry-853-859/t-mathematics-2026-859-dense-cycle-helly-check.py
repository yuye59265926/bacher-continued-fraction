"""Cold replay for #859; A382 is the only same-directory dependency."""
from pathlib import Path
from runpy import run_path
a=run_path(str(Path(__file__).with_name("t-tool-2026-positive-helly-edge-split.py")))
cases=[]
for d,q in ((2,1),(2,2),(2,3),(2,5),(2,7),(3,3),(3,4),(3,6),(4,5),(4,6)):
    b=a["beta_max"](d,q)
    cases.extend((d,q,j) for j in sorted({0,b//2,b}))
moves=leaves=internals=0; kinds=set()
for d,q,B in cases:
    g=a["geometry"](d,q,B)
    H=set(g["hidden"])
    inner=sum(u in H and v in H for u,v in g["edges"])
    assert len(H)==q and inner==q-1+B and len(g["owner"])==(d-1)*q+2-B
    assert len(set(g["P"]))==len(g["P"])
    assert len(g["edges"])==d*q+1
    for s,eps,ww in g["steps"]:
        assert len(ww)==d+1 and all(x>0 for x in ww)
        assert all(x==eps*sum(ww) for x in ww[2:])
        kinds.add(s)
    out=a["certify"](g)
    assert a["verify"](out)
    for i in range(len(out["edges"])):
        X=a["delete"](out,i,False)
        assert all(X[j]==a["mul"](g["P"][j],out["scale"]) for j in g["owner"])
    moves+=len(g["steps"]); leaves+=len(g["owner"]); internals+=inner
# Exercise every available mixed step order at a dimension not used above.
d=5; g=a["seed"](d,d+1,4)
for s in (2,4,3,5,1):
    data=a["split"](g,s)
    assert len(data["hidden"])==d+2
    assert data["steps"][-1][0]==s and a["verify"](a["certify"](data))
    leaves+=len(data["owner"]); internals+=len(data["edges"])-len(data["owner"])
    kinds.add(s)
assert kinds=={1,2,3,4,5}
print(f"PASS: {len(cases)+5} rational circuits, {moves+5} positive edge moves,"
      f" {leaves} leaf deletions and {internals} internal deletions with full coordinate verification.")
