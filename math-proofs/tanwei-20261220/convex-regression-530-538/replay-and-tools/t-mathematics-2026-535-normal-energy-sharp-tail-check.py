"""Author replay for #535, Python 3 standard library only.

Put this file beside normal_energy_tail.py (A58) and run python on this file.
Checks exact rational certificates, not a formal proof or independent review.
"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import combinations
import sys

from normal_energy_tail import (gap_envelope, main, normal_annulus, normal_tail,
                                nonzero_endpoint, power_upper)


def stress_tool():
    powers = 0
    for a in range(1,12):
        for b in range(1,10):
            for p in range(-7,8):
                for q in range(1,8):
                    x,e = Q(a,b),Q(p,q)
                    z = power_upper(x,e)
                    assert (z/2)**e.denominator < x**e.numerator <= z**e.denominator
                    powers += 1
    assert power_upper(0, Q(1,3)) == 0
    assert gap_envelope(Q(1,2),2,2) == (16,2)
    assert nonzero_endpoint(1,Q(1,8),1,3) == (Q(1,30),12)
    assert normal_tail(1,2,1,Q(1,2),1,Q(1,8),1,0) == 0
    t = [Q(1,2**k) for k in range(12,-1,-1)]
    x = [s/(1+s) for s in t]
    g = [v*v/2 for v in x]
    for s,v in zip(t,x):
        assert v <= normal_tail(s,Q(1,2),2,Q(1,2),1,Q(1,4),2,2)
    n = 0
    for i,j in combinations(range(len(t)),2):
        assert x[j]-x[i] <= normal_annulus(t[i],t[j],g[i],g[j],Q(1,2),1,Q(1,4),2,2)
        n += 1
    argv = sys.argv
    variants = [
        (["tail","1/64","2","4/3","1/2","1","1/8","1","3"], [1]),
        (["annulus","1/12","1/8","1/300","1/200","1/2","1","1/8","1","3"], [1]),
        (["nonzero","1","1/8","1","3"], [Q(1,30),12]),
        (["gap","1/2","2","2"], [16,2]),
    ]
    try:
        for args,expected in variants:
            sys.argv = ["normal_energy_tail.py",*args]
            out = StringIO()
            with redirect_stdout(out):
                main()
            fields = list(map(Q,out.getvalue().split()))
            if len(expected)==1:
                assert len(fields)==1 and fields[0]>0
            else:
                assert fields==expected
    finally:
        sys.argv=argv
    return powers, n, len(variants)


def disk():
    points = pairs = 0
    for r in [1,2,3,4,5,6,7]:
        rows = []
        for i in range(4,30):
            w=Q(1,2**i)
            x,y=2*w*w/(1+w*w),2*w/(1+w*w)
            fx=x+1 if r==1 else x**(r-1)
            ap=y/(1-x)
            t=fx*ap/(1-y-x*ap)
            n=(fx+t*x)/(1-x)
            assert (x-1)**2+y*y==1 and t>0 and n>0
            assert t*(y-1)==-n*y  # n is the norm of the supported gradient
            exp=1 if r==1 else 2*r-1
            assert 0<t<=Q(4)*y**exp
            G=(x*x+(y-1)**2)/2
            rows.append((t,x,y,n,G))
            points += 1
        for (t,x,y,n,G),(s,z,w,k,J) in combinations(rows,2):
            assert t>s
            left=((t+s)/2+(n+k)/4)*((x-z)**2+(y-w)**2)
            assert left <= (t-s)*(J-G)
            pairs += 1
    return points,pairs


def interior():
    n=signs=0
    for k in range(2,13):
        for j in range(4,16):
            w=Q(1,2**j)
            u=w**k
            def xy(z):
                return k*(9+z)*w**(2*k-1)/4,(1+z)*u/4
            def h(z):
                x,y=xy(z)
                return x*x+y*y+z*z-2*z+w*x-u*y-u*u
            lo,hi=Q(0),Q(1,8)
            assert h(lo)>0>h(hi)
            for _ in range(60):
                mid=(lo+hi)/2
                value=h(mid)
                signs += 1
                if value==0:
                    lo=hi=mid
                    break
                if value>0:
                    lo=mid
                else:
                    hi=mid
            # At the exact algebraic root in this interval, x,y are
            # affine in z; in u the affine-envelope stationarity holds.
            for z in (lo,hi):
                x,y=xy(z)
                q=(1+z)/(2*(1-z))
                assert Q(1,k)*x==(y+2*u)*w**(k-1)
                assert y+q*(2*y-u)==0
                assert Q(1,2)<1-(1+2*q)*x-q*w<1
            yl=xy(lo)[1]
            zh=hi
            xh,yh=xy(zh)
            qh=(1+zh)/(2*(1-zh))
            th=xh/(1-(1+2*qh)*xh-qh*w)
            assert yl**(2*k-1)*4**(2*k-1)*(5*k)**k >= th**k
            assert yh<=Q(9,32)*u and th<=5*k*w**(2*k-1)
            n+=1
    return n,signs


if __name__=="__main__":
    powers, annuli, cli=stress_tool()
    points,pairs=disk()
    witnesses,signs=interior()
    print(f"{powers} power roundings; {annuli} exact-gap annuli; {cli} CLI modes")
    print(f"{points} exact circle KKT points; {pairs} two-point curved energy checks")
    print(f"{witnesses} interior-slice algebraic witnesses; {signs} rational root-sign tests")
