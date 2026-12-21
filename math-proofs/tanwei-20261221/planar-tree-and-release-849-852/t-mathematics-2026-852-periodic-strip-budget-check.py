"""Cold replay for #852, using only A375 in the same directory."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
from runpy import run_path

a=run_path(str(Path(__file__).with_name("t-tool-2026-strip-cycle-certificate.py")))
mk, mm, verify = (a[k] for k in ("compile_strip", "min_mean", "verify_mean"))

# 1D analytic jump at r=5/3, both radii and grid round-off exact.
for den in (2,3,4,5,6,7,9,10):
    z=a["grid"](4,den,1); eps=a["radius_error"]((1,),den)
    assert eps==F(1,den)
    for r, want in ((F(4,3),F(1,2)),
                    (F(5,3),F(1,2) if den%3 else F(0)),
                    (F(5,3)+eps,F(0))):
        h=mk((1,),(1,),(((-2,),),((2,),)),z,r*r)
        ans=mm(h)
        assert ans[0]==want and verify(h["edges"],*ans)
        opt=a["anchored_grid"](h,30,(0,),(0,))
        assert opt is not None and opt[0]>=0
        if den%3==0 and r==F(5,3):
            c, path=opt
            assert len(path)==31 and c<=2
            val=sum(abs(path[i][0]-(2 if i%2 else -2))>r for i in range(1,30))
            assert c==val and max(abs(1+y[0]-x[0]) for x,y in zip(path,path[1:]))<=r

# Sparse aligned states recover a 78-cycle at the genuinely 2D plateau.
z=tuple((F(-1,3)+F(j,57),y) for j in range(39) for y in (F(-1,6),F(2,3)))
leaves=(((0,-1),),((0,F(3,2)),))
for r2, want in ((F(7,9)-F(1,10**6),F(1,2)),(F(7,9),F(19,39))):
    h=mk((1,0),(F(3,4),1),leaves,z,r2)
    m,p,c=mm(h)
    assert m==want and verify(h["edges"],m,p,c)
    assert not verify(h["edges"],m-F(1,100),p,c)
    if r2==F(7,9):
        assert len(c)==78
        phase, states = zip(*(divmod(j,len(z)) for j in c))
        assert sum(h["c"][i][j] for i,j in zip(phase,states))==38
        assert any(z[j][1]<0 for j in states) and any(z[j][1]>0 for j in states)

# Arbitrary directed SCCs (including isolated/cycleless cases), independent brute check.
def brute(edges):
    ans=[]
    for root in range(len(edges)):
        def go(u,seen,w):
            for v,c in edges[u]:
                if v==root:
                    ans.append(F(w+c,len(seen)))
                elif v>root and v not in seen:
                    go(v,seen|{v},w+c)
        go(root,{root},0)
    return min(ans) if ans else None

rng=Random(852)
for i in range(170):
    n=1+i%7
    e=tuple(tuple((j,rng.randrange(7)) for j in range(n) if rng.randrange(5)<2)
            for _ in range(n))
    want=brute(e); ans=mm({"edges":e})
    assert (None if ans is None else ans[0])==want
    if ans is not None:
        assert verify(e,*ans)
    if i==0:
        assert mm({"edges":((),)}) is None
print("PASS: 24 exact 1D grid/anchor windows, 2 aligned 2D cycle windows,"
      " 170 directed graph oracle tests; all mean certificates verified.")
