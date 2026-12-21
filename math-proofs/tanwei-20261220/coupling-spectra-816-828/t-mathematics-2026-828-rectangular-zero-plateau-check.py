"""Cold author replay, pure Python 3.10+. Put A351 beside this script."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-rectangular-zero-plateau.py")))
menu,cen,construct,norm=(A[x] for x in ("raw_menu","center","construct","norm2_le"))
rng=Random(828351)

def check(out,H=None,spectral=False):
    m,n=out["m"],out["n"]; f=out["entry"]
    P=[[f(i,j) for j in range(n)] for i in range(m)]
    assert all(sum(row)==F(1,m) for row in P)
    assert all(sum(col)==F(1,n) for col in zip(*P))
    assert all(x>=0 for row in P for x in row)
    assert sum(x==0 for row in P for x in row)==out["zero_count"]
    C=[[m*n*x-1 for x in row] for row in P]
    if H is not None:
        i=j=0
        for h in H:
            u,v=len(h),len(h[0])
            for a,row in enumerate(h): assert list(row)==C[i+a][j:j+v]
            i+=u; j+=v
    if spectral: assert norm(C,out["bound"]**2)

nr=0
for r in range(2,7):
    k=r+1
    for m in range(1,10):
        for n in (r*m,r*m+1,k*m-1,k*m,k*m+3,3*k*m):
            cap=A["envelope"](m,n,r)
            for z in sorted({0,1,r*m-1,r*m,r*m+1,cap}):
                if z>cap: continue
                H,q=menu(m,n,r,z)
                assert sum(len(B) for B in H)==m
                assert sum(len(B[0]) for B in H)==n
                assert q==((z+m-1)//m)
                assert sum(x==-1 for B in H for row in B for x in row)==z
                assert all(norm(B,q) for B in H)
                for B in H:
                    assert len(B)<=k and F(len(B[0]),n)<=F(2*k+1,m)
                nr+=1

# Analytic boundary constants and non-overlap of ideal low rows.
neq=0
for r in range(2,60):
    k=r+1; eta=F(1,2**20*k**8); B=F(1,512*k**3)
    assert 2*eta*(k+eta)<=B*B
    assert eta+2*r*B < F(2*k,r*(r-1))
    assert eta+2*B < F(1,64*k**3)
    assert F(1,4*k)+F(1,32*k**3)<F(k,r*r)
    assert F(1,2)+F(1,8*k)<1
    for c in range(1,r+1):
        for b in range(c+1):
            assert abs(k*b-c)>=1
            neq+=1
    # One-column-short obstruction indices have same target and modular condition.
    m=4*k-1
    n=r*m
    assert (n-1)%k==0 and A["envelope"](m,n,r)==A["envelope"](m,n-1,r)

# Independent exact rational margins and full-projection norm on irregular blocks.
ng=0
for _ in range(9):
    blocks=[]
    for _ in range(8):
        u=rng.randrange(1,4); v=rng.randrange(1,5)
        blocks.append([[F(rng.randrange(-4,6),4) for _ in range(v)] for _ in range(u)])
    upper=[max(max(sum(abs(x) for x in row) for row in B),
               max(sum(abs(x) for x in col) for col in zip(*B))) for B in blocks]
    out=cen(blocks,upper)
    check(out,H=blocks,spectral=True)
    ng+=1

nt=0
for r,m,n in ((2,29,58),(2,35,70),(2,32,107),(3,38,114),(3,41,165),
              (4,47,189),(4,49,247),(5,58,303)):
    lo=0; top=A["envelope"](m,n,r)
    for z in (lo,r*m-1,r*m+1,top):
        H,_=menu(m,n,r,z); ans=construct(m,n,r,z)
        check(ans,H=H); assert ans["zero_count"]==z
        nt+=1
nd=0
for m,n,d in ((2,3,0),(2,4,2),(3,10,3),(5,11,2),(7,35,5),(9,89,8)):
    out=A["exact_disjoint"](m,n,d); check(out)
    C=[[m*n*out["entry"](i,j)-1 for j in range(n)] for i in range(m)]
    for i in range(m):
        for j in range(m):
            a=sum(x*y for x,y in zip(C[i],C[j]))
            assert a==out["exact_bound_squared"]*((i==j)-F(1,m))
    nd+=1
print("PASS",nr,"raw budgets;",neq,"integer-overlap controls;",ng,
      "arbitrary rectangular centered blocks;",nt,"exact rectangular couplings;",nd,"closed-form rectangular optima.")
