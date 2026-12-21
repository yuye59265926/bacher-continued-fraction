"""Cold author replay #825 (Python standard library, A348 beside this file)."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-uniform-zero-menu.py")))
center,plan,raw,op,four,almost=(A[k] for k in ("center","plan","four_zero_raw",
    "certify_norm","four_zero","almost_four"))
rng=Random(825348)

def mat(out):
    m=out["m"]; f=out["entry"]
    return [[f(i,j) for j in range(m)] for i in range(m)]

def test_table(out,z=None,H=None,spectral=False):
    M=mat(out); m=len(M)
    assert all(sum(row)==1 for row in M)
    assert all(sum(col)==1 for col in zip(*M))
    assert all(x>=0 for row in M for x in row)
    assert sum(x==0 for row in M for x in row)==out["zero_count"]
    if z is not None: assert out["zero_count"]==z
    C=[[m*x-1 for x in row] for row in M]
    if H is not None:
        u=0
        for h in H:
            for i,row in enumerate(h):
                assert list(row)==C[u+i][u:u+len(h)]
            u+=len(h)
    if spectral: assert op(C,out["scaled_rho_upper"])

# Raw Gram and claimed norms, before any stochastic centering.
for n,offsets in ((13,{0,1,3,9}),(15,{0,1,3,7})):
    Z=[{(i+k)%n for k in offsets} for i in range(n)]
    H=raw(n)
    assert op(H,F(15,7))
    for i in range(n):
        for j in range(n):
            gram=len(Z[i]&Z[j])
            assert gram==(3*(i==j)+1 if n==13 else
                          4*(i==j)+1-(i%5==j%5))
            assert (H[i][j]==-1)==(j in Z[i])
assert not op(raw(15),F(15,7)-F(1,1000))
assert op([[-1,1],[1,-1]],2)
assert not op([[-1,1],[1,-1]],F(199,100))

# A menu only proves membership for its own lengths; brute check.
Nmenu=0
for sizes in ((13,15),(7,13),(4,6,10),(6,9,20),(11,),(1,9,11),(10,16,21)):
    p=plan(sizes)
    reachable=[True]+[False]*220
    for m in range(221):
        if m:
            reachable[m]=any(s<=m and reachable[m-s] for s in sizes)
        c=p["counts"](m)
        assert (c is not None)==reachable[m]
        if c is not None: assert sum(s*k for s,k in zip(sizes,c))==m
        Nmenu+=1
assert plan((13,15))["conductor_normalized"]==168

# Irregular/asymmetric uncentered raw matrices and finite spectral verification.
Nraw=0
for trial in range(14):
    H=[]
    for _ in range(7):
        n=rng.randrange(1,4)
        H.append([[F(rng.randrange(-4,6),4) for _ in range(n)] for _ in range(n)])
    upper=[max(max(sum(abs(x) for x in row) for row in h),
               max(sum(abs(x) for x in col) for col in zip(*h))) for h in H]
    ans=center(H,upper); test_table(ans,H=H,spectral=True)
    Nraw+=1
H=[[[-1]*4 for _ in range(4)] for _ in range(5)]
ans=center(H,[4]*5); M=mat(ans); test_table(ans,H=H,z=80,spectral=True)
assert M[0][7]==F(1,16)
C=[[20*x-1 for x in row] for row in M]
assert op(C,5) and not op(C,F(499,100))  # O(1/m) loss genuinely needed.

# Preserve exact budgets by selectively erasing raw -1 cells.
Nsynth=0
for m in (168,169,170,173,182,191,200,211):
    for z in (0,3*m,3*m+1,4*m-1,4*m):
        test_table(four(m,z),z=z)
        Nsynth+=1
for m in range(84,101):
    mx=4*m-7*((2*m)%13)
    full=almost(m)
    test_table(full,z=mx)
    Nsynth+=1
    if mx>3*m:
        test_table(almost(m,3*m+1),z=3*m+1)
        Nsynth+=1
# Rejection controls.
for fun,args in ((center,([[[0]]], [0])),
                 (center,([[[1]]]*4,[0]*4)),
                 (center,([[[200]]]*4,[200]*4)),
                 (four,(167,)),
                 (almost,(84,337))):
    try: fun(*args)
    except ValueError: pass
    else: raise AssertionError(("unexpected success",fun,args))

print("PASS",Nmenu,"menu/DP comparisons;",Nraw,"generic rational glues;",Nsynth,
      "exact-budget coupling tables; Gram, strict PSD, sharp loss order and rejection controls.")
