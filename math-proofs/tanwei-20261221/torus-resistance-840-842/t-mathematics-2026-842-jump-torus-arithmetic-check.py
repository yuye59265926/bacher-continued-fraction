"""Cold replay #842/A365. Standard library and same-directory tool only."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from math import pi,log,sqrt,isclose,gcd
a=run_path(str(Path(__file__).with_name("t-tool-2026-jump-torus-arithmetic.py")))
fit,meas,S,off,pref,dd,gap=(a[k] for k in ("fit","measured","sums","offset","prefactor","critical_difference","gap5"))

def direct(n,j,a,d):
    N=n*n
    L=[[F(0)]*(N+1) for _ in range(N-1)]
    for x in range(n):
        for y in range(n):
            u=x*n+y
            for h,k,c in ((1,0,a),(0,1,a),(j,0,d),(0,j,d)):
                v=((x+h)%n)*n+(y+k)%n
                if u:
                    L[u-1][u-1]+=c
                if v:
                    L[v-1][v-1]+=c
                if u and v:
                    L[u-1][v-1]-=c;L[v-1][u-1]-=c
    ij=(n-1,j*n-1)
    for k,i in enumerate(ij):
        L[i][-2+k]=1
    for j in range(N-1):
        v=L[j][j];assert v>0
        L[j]=[q/v for q in L[j]]
        for i in range(N-1):
            if i!=j and L[i][j]:
                v=L[i][j];L[i]=[q-v*r for q,r in zip(L[i],L[j])]
    return tuple(L[v][-2+j] for j,v in enumerate(ij))

cases=((5,2,F(0),F(3,5)),(6,2,F(1,23),F(2,3)),(7,3,F(3,7),F(2,5)),
       (8,3,F(2,5),F(0)),(7,2,F(1,11),F(5,13)))
for n,m,u,d in cases:
    p=direct(n,m,u,d)
    f=meas(n,m,float(u),float(d))
    assert all(isclose(x,float(y),rel_tol=7e-12) for x,y in zip(f,p))
    x,y,state=fit(n,m,f[0]/f[1])
    assert abs(x-float(u)*f[1])<2e-11 and abs(y-float(d)*f[1])<2e-11

assert abs(pref(2)-4*sqrt(2))<1e-12
g,tail=gap()
assert tail<1e-20 and -.311<g<-.307
assert abs(off(301,5)-off(302,5)-g)<.004
assert abs(off(601,5)-off(602,5)-g)<.002
for n in (301,302,304,305):
    assert abs(off(n,5,.3)-off(n,5)-dd(5,n%5,.3))<.0003
u=.1
assert fit(301,5,(2/pi)*log(301)+u)[0]==0
assert fit(302,5,(2/pi)*log(302)+u)[0]>0
for n,m in ((360,2),(360,3),(360,5)):
    t=2.
    x,y,z=fit(n,m,t*log(n))
    g=gcd(n,m)
    assert x>0
    assert abs((g*g-1)/(n*n*x/y)-(t-2/pi)*log(n)+off(n,m))<.04
    assert fit(n+1,m,t*log(n+1))[0]==0
for m in (2,3,5):
    n=1200
    r=5e-4
    # The continuum bulk constant (not the finite r critical kernel).
    assert abs(S(n,m,r)[0]*pi-log(1/r)-log(pref(m)))<.009
# A modest box need not resolve the smallest m=5 soft peak.
assert abs(S(360,5,5e-4)[0]*pi-log(2000)-log(pref(5)))>.2
print("PASS: 5 rational network controls; gcd=2,3,5; m=5 equal-gcd split;",
      "offset gap %.9f"%gap()[0])
