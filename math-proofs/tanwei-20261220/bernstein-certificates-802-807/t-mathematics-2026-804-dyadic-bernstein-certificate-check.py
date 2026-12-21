"""Author cold replay for #804/A327, standard library only."""
from fractions import Fraction as F
from pathlib import Path
import random
import runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-dyadic-bernstein-certificate.py")))
B,C,S=(A[k] for k in ("interval_coefficients","certify","bisect_bernstein"))
pure,proxy,df=A["pure_defect"],A["depth_proxy"],A["dyadic_dist"]


def coeff(P,D,a,d):
    j=(a*2**d).numerator//(a*2**d).denominator
    return B(P,D,F(j,2**d),F(j+1,2**d))


def local_depth(P,D,a,eps):
    d=0
    while min(coeff(P,D,a,d))<-eps:
        d+=1
    return d


def checks():
    r=random.Random(804)
    split=0
    for D in range(2,10):
        P=[F(r.randrange(-10,11),13) for _ in range(D+1)]
        for d in range(5):
            for j in range(2**d):
                l=F(j,2**d);m=F(2*j+1,2**(d+1));u=F(j+1,2**d)
                assert S(B(P,D,l,u))==(B(P,D,l,m),B(P,D,m,u))
                split+=1
    single=0
    a0=sum((F(1,2**j) for j in (4,8,16,32,64,128)),F(0))+F(1,3*2**300)
    for a in (F(1,3),F(5,7),F(9,32),a0):
        for m in (2,4,6):
            P=A["power_root"](a,m)
            for L in (10,25,50,100,200,400):
                eps=F(1,2**L)
                leaves,blocked=C(P,m,eps)
                assert not blocked
                ref=next(d for d in range(L+1) if pure(a,m,d)<=eps)
                assert len(leaves)==1+ref and max(d for d,j,q in leaves)==ref
                assert pure(a,m,ref)==max(F(0),-min(coeff(P,m,a,ref))), (a,m,ref)
                prox=proxy(a,m,eps)
                assert abs(prox-ref)<=2
                single+=1
    for d in (4,8,16,32,64):
        e=pure(a0,2,d)
        assert pure(a0,2,d-1)>e
        tree,fail=C(A["power_root"](a0,2),2,e)
        assert len(tree)==d+1 and not fail
        assert df(a0,d)>0

    # Mixed multiplicities and an exact dyadic split; nuisance splits stabilize.
    R=((F(1,3),2),(F(1,2),4),(F(4,5),6))
    P=A["polynomial_from_roots"](R)
    D=len(P)-1
    delta=set()
    proxerr=[]
    for L in (200,263,333,444,555,690):
        eps=F(1,2**L)
        leaves,blocked=C(P,D,eps)
        assert not blocked
        n=len(leaves)
        delta.add(n-sum(local_depth(P,D,a,eps) for a,m in R if a.denominator&(a.denominator-1)))
        proxerr.append(n-sum(proxy(a,m,eps) for a,m in R))
        # Exact reconstruction of each stored leaf, rather than trusting the split tree.
        for d,i,c in leaves:
            val=B(P,D,F(i,2**d),F(i+1,2**d))
            assert all(x>=0 for x in c)
            assert c==tuple(x+eps for x in val)
    assert len(delta)==1
    assert max(proxerr)-min(proxerr)<20
    F0=A["power_root"](F(1,3),4)
    assert C(F0,4,0,cap=80)[1]
    assert min(B(F0,4,0,F(1,3)))>=0 and min(B(F0,4,F(1,3),1))>=0
    F1=A["power_root"](F(5,32),4)
    L,U=C(F1,4,0)
    assert not U and len(L)==6

    # Irrational root although polynomial source and all computed coefficients rational.
    pp=(F(1,4),F(0),F(-1),F(0),F(1)) # (x^2-1/2)^2
    depths=[]
    for L in (64,128,256,512):
        T,U=C(pp,4,F(1,2**L))
        assert not U
        depths.append(len(T))
    assert depths==sorted(depths) and all(0<n<L for n,L in zip(depths,(64,128,256,512)))
    print("PASS #804/A327:",split,"direct child reconstructions;",single,
          "pure-root trees; 5 long-tail thresholds, 6 mixed-root exact trees,",
          "dyadic versus non-dyadic zero-base controls and 4 algebraic-root exact trees.")
if __name__=="__main__":
    checks()
