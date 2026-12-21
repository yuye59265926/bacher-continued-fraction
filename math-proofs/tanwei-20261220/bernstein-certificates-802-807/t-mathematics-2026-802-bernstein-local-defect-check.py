"""Author cold replay for #802/A325, Python 3.10+ standard library."""
from fractions import Fraction as F
from math import factorial, comb, sqrt
from pathlib import Path
import random
import runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-bernstein-local-defect.py")))
I,coef,minimum=(A[k] for k in ("indices","bernstein_coeff","min_bernstein"))
sym,value,sh=(A[k] for k in ("interior_symbol","evaluate","shift"))


def multi(a):
    p=factorial(sum(a))
    return p//prod_fac(a)


def prod_fac(a):
    out=1
    for j in a:
        out*=factorial(j)
    return out


def literal(P,N,b):
    # Direct coefficients of sum c_gamma x^gamma (x0+...+xd)^(N-|gamma|).
    num=F(0)
    for a,c in P.items():
        rem=tuple(i-j for i,j in zip(b,a))+(N-sum(b),)
        if min(rem)>=0:
            num+=c*multi(rem)
    return num/multi(tuple(b)+(N-sum(b),))


def convolution_symbol(Q,z,y):
    # Independent Gaussian expectation at y in the 1-dimensional examples.
    u=z*(1-z)
    return sum(c*sum(F(comb(k[0],j))*y**(k[0]-j)*u**(j//2)*
                            F(factorial(j),2**(j//2)*factorial(j//2))
                     for j in range(0,k[0]+1,2)) for k,c in Q.items())


def checks():
    rng=random.Random(802)
    literal_count=0
    for d in (1,2,3):
        for N in range(3,9):
            P={a:F(rng.randrange(-5,6),11) for a in I(d,3)}
            for x in I(d,N):
                assert coef(P,N,x)==literal(P,N,x)
                literal_count+=1

    z=F(1,2)
    P0={(4,):F(1)}
    P=sh(P0,(-z,))
    Q=sym(P0,(z,))
    assert Q=={(4,):F(1),(2,):-F(3,2),(0,):F(3,16)}
    for a in (-3,-2,F(-3,5),0,F(2,3),2,3):
        assert convolution_symbol(Q,z,a)==a**4
    for N in (256,512,1024,2048):
        b,x=minimum(P,N)
        assert abs(-b*N*N-F(3,8))<F(2,N)
        y=(F(x[0],N)-z)*sqrt(N)
        assert abs(y*y-0.75)<0.08
    P2=sh({(2,):F(1)},(-z,))
    for e in (F(1,64),F(1,200),F(1,500)):
        m=A["certificate_degree"](P2,e)
        assert m and minimum(P2,m)[0]>=-e and minimum(P2,m-1)[0]<-e

    # 2D covariance whitening, Q(y) = (y.Sigma^-1.y)^2 -8 y.Sigma^-1.y +8.
    p0={(4,0):F(36),(3,1):F(72),(2,2):F(108),(1,3):F(72),(0,4):F(36)}
    R=sym(p0,(F(1,3),F(1,3)))
    assert R==p0|{(2,0):F(-48),(1,1):F(-48),(0,2):F(-48),(0,0):F(8)}
    p=sh(p0,(-F(1,3),-F(1,3)))
    d=0
    for N in (900,3600,14400):
        for y1,y2 in ((0,0),(F(4,5),0),(F(-4,5),0),(F(1,4),F(-1,4)),(1,1)):
            a=(round(N/3+y1*sqrt(N)),round(N/3+y2*sqrt(N)))
            Y=tuple((F(i,N)-F(1,3))*sqrt(N) for i in a)
            v=float(value(R,Y))
            b=float(coef(p,N,a)*N*N)
            assert abs(v-b)<320/sqrt(N),(N,v,b)
            d+=1

    V2={(2,0):F(1),(1,1):F(-1),(0,2):F(1)}
    V4={(4,0):F(1),(0,4):F(1)}
    V5=V4|{(2,3):F(-1)}
    assert A["vertex_defect"](V2,F(1,4))[:3]==(2,F(1),(1,1))
    assert A["vertex_defect"](V4,F(1,8))[:3]==(None,F(0),None)
    assert A["vertex_defect"](V5,F(1,8))[:3]==(5,F(36),(3,3))
    for N in (8,16,24,32,64):
        b,u=minimum(V2,N)
        assert b==-F(1,N*(N-1)) and u==(1,1)
        b,u=minimum(V5,N)
        if N==8:
            assert (b,u)==(-F(1,70),(4,4))
        else:
            assert b==-F(36,A["fall"](N,5)) and u==(3,3)
    print("PASS #802/A325:",literal_count,"independent homogeneous coefficients;",
          "7 Gaussian inverse checks; 4 quartic minima, 3 exact degree thresholds;",
          d,"two-dimensional local symbols and 3 vertex profiles.")
if __name__=="__main__":
    checks()
