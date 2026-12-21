"""Cold replay for #840. Same directory as A363; Python stdlib only."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from math import pi,log,isclose
A=run_path(str(Path(__file__).with_name("t-tool-2026-parity-torus-resistance.py")))
sums,fit,meas,off,diff=(A[k] for k in ("sums","fit","measured","offset","mass_difference"))

def direct(n,a,d):
    # Actual graph grounded at origin, solve two rational current injections.
    N=n*n
    L=[[F(0)]*(N+1) for _ in range(N-1)]
    for x in range(n):
        for y in range(n):
            u=x*n+y
            for h,k,c in ((1,0,a),(0,1,a),(1,1,d),(1,-1,d)):
                v=((x+h)%n)*n+(y+k)%n
                if u:
                    L[u-1][u-1]+=c
                if v:
                    L[v-1][v-1]+=c
                if u and v:
                    L[u-1][v-1]-=c;L[v-1][u-1]-=c
    ijs=(n-1,n)
    L[ijs[0]][-2]=1
    L[ijs[1]][-1]=1
    for j in range(N-1):
        v=L[j][j]
        assert v>0
        L[j]=[q/v for q in L[j]]
        for i in range(N-1):
            if i!=j and L[i][j]:
                v=L[i][j];L[i]=[q-v*r for q,r in zip(L[i],L[j])]
    return L[ijs[0]][-2],L[ijs[1]][-1]

cases=((5,F(4,11),F(9,13)),(6,F(1,121),F(4,5)),
       (5,F(0),F(7,12)),(6,F(7,12),F(0)),(7,F(3,5),F(2,7)))
for n,a,d in cases:
    ee=direct(n,a,d)
    p=meas(n,float(a),float(d))
    assert all(isclose(p0,float(q),rel_tol=5e-12) for p0,q in zip(p,ee))
    ell=p[0]/p[1]; x,y,state=fit(n,ell)
    pp=meas(n,x,y)
    assert isclose(pp[1],1,abs_tol=8e-12)
    if x:
        assert isclose(pp[0],ell,rel_tol=8e-12)
    else:
        assert pp[0]<=ell+8e-12
    assert isclose(x,float(a)*p[1],abs_tol=1e-11)
    assert isclose(y,float(d)*p[1],abs_tol=1e-11)

cs=2/pi
N=320
assert abs((off(N+1,0)-off(N,0))-cs*log(2))<1.2e-5
assert abs(off(N+1,1)-(2*off(N,2)-off(N,1)+cs*log(2)))<3e-5
for half in (False,True):
    n=N+int(half)
    for x in (.1,.7,2.):
        err=abs(off(n,x)-off(n,0)-diff(x,half,200))
        assert err<8e-5,(n,x,err)
x,y,st=fit(N,.9*log(N))
assert x>0 and st=="both active"
assert abs((1/(N*N*x/y))-(.9-cs)*log(N)+off(N,0))<.06
assert fit(N+1,.9*log(N+1))[0]==0.0
for n in (N,N+1):
    x,y,st=fit(n,.4*log(n))
    assert x>0 and abs((x/y)*n**(.4*pi)-4)<.25
assert fit(N,cs*log(N)+.6)[0]>0
assert fit(N+1,cs*log(N+1)+.6)[0]==0
for n in (N,N+1):
    x,y,st=fit(n,cs*log(n)+.15)
    assert x>0 and abs(off(n,n*n*x/y)-.15)<.001
print("PASS: 5 full rational Laplacian controls; shifted-kernel and 3 inverse regimes;",
      "baseline offsets %.8f / %.8f"%(off(N,0),off(N+1,0)))
