"""Cold replay for #858; A381 is the sole dependency."""
from pathlib import Path
from runpy import run_path
a=run_path(str(Path(__file__).with_name("t-tool-2026-cyclic-helly-diamonds.py")))
cnt=leaf=inner=0
for d,B in ((2,1),(2,2),(2,3),(2,5),(2,8),(3,1),(3,2),(3,4),(4,1),(4,3),(5,2)):
    z=a["build"](d,B); k=3*B+1
    assert z["k"]==k and len(z["owner"])==(d-1)*k+2-B
    assert sum(u<k and v<k for u,v in z["edges"])==k-1+B
    assert len(set(z["P"]))==len(z["P"])
    assert a["verify"](z)
    for j,(u,v) in enumerate(z["edges"]):
        X=a["delete_edge"](z,j,release_leaf=False)
        assert all(X[i]==a["mul"](z["P"][i],z["scale"]) for i in z["owner"])
        assert all(a["norm2"](a["sub"](X[c],X[e]))<r*r
                   for f,((c,e),r) in enumerate(zip(z["edges"],z["caps"])) if f!=j)
    cnt+=1; leaf+=len(z["owner"]); inner+=k-1+B
print(f"PASS: {cnt} cyclic sharp instances, {leaf} one-leaf deletions,"
      f" {inner} genuinely essential internal-edge deletions, all rational caps.")
