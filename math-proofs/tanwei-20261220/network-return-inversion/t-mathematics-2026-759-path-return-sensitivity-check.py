"""Author replay #759, stdlib. Adjacent t-tool-2026-path-return-sensitivity.py."""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial
from pathlib import Path
from random import Random
from sys import modules

if "a282" in modules:
    T=modules["a282"]
else:
    s=spec_from_file_location("a282",Path(__file__).with_name("t-tool-2026-path-return-sensitivity.py"))
    T=module_from_spec(s)
    modules["a282"]=T
    s.loader.exec_module(T)


def check_path(w,m,i,delta,t):
    E=lambda qq:tuple((j,j+1,x) for j,x in enumerate(qq))
    w1=list(w)
    w1[i]+=delta
    a=T.return_interval(len(m),E(w),0,t,m,K=140)
    b=T.return_interval(len(m),E(w1),0,t,m,K=140)
    x,y=T.delta_interval(a,b)
    c=T.path_bound(w,i,t,delta,m)
    lo,hi=c.rational_enclosure(140)
    assert F(0)<lo<=x<=y<=hi
    # First affected derivative can also be read directly from the
    # difference of two independently propagated signed walk moments.
    def jet(ww,k):
        u=[F(1)]+[F(0)]*(len(m)-1)
        for _ in range(k):
            z=[F(0)]*len(m)
            for j,v in enumerate(ww):
                d=v*(u[j]-u[j+1])
                z[j]-=d/m[j]
                z[j+1]+=d/m[j+1]
            u=z
        return u[0]
    assert all(jet(w,k)==jet(w1,k) for k in range(2*i+1))
    cod=jet(w,2*i+1)-jet(w1,2*i+1)
    assert cod*t**(2*i+1)/factorial(2*i+1)==hi


def cases():
    R=Random(1936)
    count=0
    for n in (2,3,5,9,12):
        w=tuple(F(R.randrange(2,8),5) for _ in range(n-1))
        m=tuple(F(R.randrange(3,9),5) for _ in range(n))
        for i in sorted({0,(n-2)//2,n-2}):
            for t in (F(1,3),F(3)):
                check_path(w,m,i,F(1,7),t)
                count+=1
    return count


def sign_flip():
    A,B=T.star_sign_flip(60)
    assert -F(149,10000)<A[0]<=A[1]<-F(148,10000)
    assert F(106,100000)<B[0]<=B[1]<F(107,100000)
    # At 2d+2 vertices the center edge has the same deterministic bound
    # from either endpoint. This checks the two-trace noise obstruction scale.
    for d in range(8):
        w=(1,)*(2*d+1)
        a=T.path_bound(w,d,3,F(1,7))
        assert a.leading==F(3**(2*d+1),7*factorial(2*d+1))
    return ((-149,-148),(106,107))


if __name__=="__main__":
    print("PASS exact rational path trace bounds and onset derivatives:",cases())
    print("PASS rigorous finite star sign reversal and center-edge scale:",sign_flip())
