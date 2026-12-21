"""Cold replay #891/A414. Additional A411 for four small true sharp values."""
from math import exp,log,sqrt
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

D=Path(__file__)
T=run_path(str(D.with_name("t-tool-2026-moving-star-band.py")))
V=run_path(str(D.with_name("t-tool-2026-star-variance-sharpness.py")))
K=T['KAPPA']

def kernel_check():
    for rho in (.4,1.,1.7):
        for beta in (.2,.5,1.,2.5,4.,7.):
            n=18000;c=beta/2;tau=T['band_tau'](1,beta,rho)
            X=[(i+.5)*beta/n-c for i in range(n)]
            f=[rho/4*max(0.,tau-x*x) for x in X]
            assert abs(beta/n*sum(f)-1)<2.e-8
            val=beta/n*sum(2*w*w/rho+w*x*x for x,w in zip(X,f))
            assert abs(val-T['band_coefficient'](beta,rho))<5.e-8
        R=(3/rho)**(1/3)
        assert abs(T['band_coefficient'](2*R,rho)-.6*R*R)<1.e-12
    print("18 independent quadratures of the clipped parabolic variational profile")

def main():
    kernel_check()
    for n in (9,15,21,27):
        a=[1+F(2*i+1,5*n) for i in range(n)]
        b=F(3,5);q,yes,_=V['sharpness_certificate']([b]+a)
        assert yes
        xs=[log(float(x)) for x in a]
        low,k=T['prefix_lower'](xs,float(b),2.5)
        hi=T['finite_upper'](n,low,float(b),log(1.4),.4,3.5,.5/n)
        assert low<=float(q)+2.e-12<=hi+4.e-12 and k>0
    print("4 finite exact A411 sharp values checked against the real-form bracket")
    for beta in (.5,1.5,3.,6.):
        arr=[T['uniform_demo'](n,beta*n**(-1/3)) for n in (2**13,2**17,2**21)]
        for lo,hi,C,k in arr:
            assert (0<=lo<=hi) and lo<=C and abs(hi-C)<.03 and k>=3
        assert arr[-1][0]>arr[0][0]
        print("beta",beta,"three scaled finite brackets",arr)
    for power in (.37,.42):
        arr=[]
        for n in (2**14,2**18,2**22):
            delta=n**(-power);h=n**(-1/3)
            lo,hi,C,k=T['uniform_demo'](n,delta)
            arr.append((lo*delta/h,hi*delta/h,C*delta/h,k))
        assert all(L<=U and abs(U-2)<.05 for L,U,C,k in arr)
        print("moving faster than N^-1/3 exponent",power,"N delta deficiencies",arr)
    print("finite arithmetic is not an interval-certified substitute for the proof")

if __name__=="__main__":main()
