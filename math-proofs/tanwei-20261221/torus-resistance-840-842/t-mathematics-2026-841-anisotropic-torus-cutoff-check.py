"""Cold replay #841/A364: standard library, same-directory tool only."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from math import pi,log,isclose
m=run_path(str(Path(__file__).with_name("t-tool-2026-anisotropic-torus-cutoff.py")))
dis,num,act,cut,ref,J=(m[k] for k in ("difference","normalized","actual","cutoff","symmetric_ratio","response_kernel"))

def direct(n,a,b,d):
    N=n*n
    L=[[F(0)]*(N+2) for _ in range(N-1)]
    for x in range(n):
        for y in range(n):
            u=x*n+y
            for h,k,c in ((1,0,a),(0,1,b),(1,1,d),(1,-1,d)):
                v=((x+h)%n)*n+(y+k)%n
                if u:
                    L[u-1][u-1]+=c
                if v:
                    L[v-1][v-1]+=c
                if u and v:
                    L[u-1][v-1]-=c;L[v-1][u-1]-=c
    ij=(n-1,0,n)
    for j,v in enumerate(ij):
        L[v][-3+j]=1
    for j in range(N-1):
        v=L[j][j]
        assert v>0
        L[j]=[q/v for q in L[j]]
        for i in range(N-1):
            if i!=j and L[i][j]:
                v=L[i][j];L[i]=[q-v*r for q,r in zip(L[i],L[j])]
    return tuple(L[v][-3+j] for j,v in enumerate(ij))

cases=((5,F(4,11),F(1,9),F(9,13)),(6,F(1,121),F(0),F(4,5)),
       (5,F(0),F(0),F(7,12)),(6,F(1,3),F(3,7),F(2,5)),
       (7,F(5,2),F(1,6),F(2,7)))
for n,a,b,d in cases:
    p=direct(n,a,b,d)
    v=act(n,float(a),float(b),float(d))
    assert all(isclose(q,float(r),rel_tol=4e-12) for q,r in zip(v,p))
    assert abs(dis(n,a,b,d)-float(p[1]-p[0]))<2e-12

for n in (160,161,320,321):
    assert abs(J(n,0,0)-1/(2*pi))<.0001
    L=.9*log(n)
    a,d,Delta,opened=cut(n,L)
    if n%2:
        assert opened and a==Delta==0
    else:
        assert not opened and abs(Delta/ref(n,L)-1/pi)<.0002
        R=act(n,a,0,d)
        assert abs(R[0]-L)<1e-10 and abs(R[2]-1)<1e-10
        assert abs((R[1]-R[0])-Delta)<1e-10
for n in (320,321):
    rho=.12/n**2; xi=.35
    X,Y,B=num(n,rho*(1+xi),rho*(1-xi))
    d=B/2
    a,b=d*rho*(1+xi),d*rho*(1-xi)
    L=X/d;gap=dis(n,a,b,d)
    s=ref(n,L)
    a0,d0,Delta,o=cut(n,L)
    assert not o and 0<gap<Delta
    assert abs(gap/s-xi/pi)<.00012
    assert abs(Delta/s-1/pi)<.00012
print("PASS: 5 full rational anisotropic solves; 4 weak-orbit cutoff regimes;",
      "2 near-critical split controls; J=1/(2pi)")
