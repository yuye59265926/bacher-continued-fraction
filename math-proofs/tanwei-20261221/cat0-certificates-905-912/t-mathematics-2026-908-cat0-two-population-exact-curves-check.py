"""A431 author cold replay; Python standard library."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path
from decimal import Decimal,localcontext

D=run_path(str(Path(__file__).with_name("t-tool-2026-cat0-two-population-frontier.py")))
real,pad,worst,tst,win,root=(D[k] for k in (
    "realization","padding_for_table","worst_padding","power_test","power_window","sqrt_box"))


def exact_models():
    # Complete-split equality for Ercan does not meet CAT(0) four-point condition.
    assert real(2,3,1,4,1) is None and real(3,3,1,4,1) is None
    assert real(3,3,4,4,3)==(1,1,1)
    assert real(1,4,999,4,1)==(0,1,0)
    assert real(2,2,4,4,F(199,100)) is None
    # A genuine Euclidean four-point orthogonal segment product.
    assert real(2,2,4,4,2)==(1,1,0)
    assert pad(2,2,4,4,2,1)==(0,0)
    # Independent same-group cancellation and normalized aggregate formula.
    R=Random(908431)
    n=0
    for p,q in product(range(1,8),repeat=2):
        for _ in range(8):
            x=F(R.randrange(1,15),8) if p>1 else 0
            y=F(R.randrange(1,15),8) if q>1 else 0
            line=F(R.randrange(1,15),8)
            A,B,C=4*x*x,4*y*y,x*x+y*y+line*line
            assert real(p,q,A,B,C)==(x*x,y*y,line*line)
            ra,rb=[R.randrange(-4,8) for i in range(p)],[R.randrange(-4,8) for i in range(q)]
            ra[0]+=3-sum(ra)
            rb[0]+=-3-sum(rb)
            z=ra+rb
            da=sum(t*t for t in ra)-F(9,p)
            db=sum(t*t for t in rb)-F(9,q)
            h=F(1,p)+F(1,q)
            T=lambda i,j: 0 if i==j else A if max(i,j)<p else B if min(i,j)>=p else C
            Q=sum(z[i]*z[j]*T(i,j) for i,j in product(range(p+q),repeat=2))
            lo,hi=pad(p,q,A,B,C,0)
            agg=9*((1-F(1,p))*A+(1-F(1,q))*B-2*C)
            assert Q==agg-A*da-B*db
            assert lo==hi==max(F(0),agg/(9*h))
            n+=1
    return n


def front_tests():
    n=0
    for m in range(4,25):
        for c in (F(0),F(1,8),F(1),F(2),F(4),F(6),F(10),F(50)):
            lo,hi,branch,_=worst(m,c)
            assert 0<=lo<=hi
            for p in range(1,m):
                q=m-p
                if p==1 or q==1:
                    a,b=(0,4) if p==1 else (4,0)
                    assert pad(p,q,a,b,1,c)[0]<=hi
                    n+=1
                else:
                    for u in (F(1,10),F(1,2),F(4,5),F(9,10),F(99,100),F(1)):
                        for a,b in ((4*u*u,4),(4,4*u*u)):
                            k,l=pad(p,q,a,b,(a+b)/4,c)
                            assert k<=hi
                            if lo>0 and a==b==4 and p==m//2 and m>=6 and m!=7:
                                assert max(k,lo)<=min(l,hi)
                            n+=1
            if m==7 and c==10:
                assert branch=="unequal-radii"
                assert pad(3,4,4,4,2,c)[1]<lo
                assert pad(3,4,4*F(99,100)**2,4,1+F(99,100)**2,c)[0]<=hi
    assert worst(7,8)[2]=="equal-radii" and worst(7,F(33,4))[2]=="unequal-radii"
    assert worst(6,4)[0]>0 and worst(6,5)[:2]==(0,0)
    assert worst(5,F(7,8))[:2]==(F(1,10),)*2
    return n


def exponent_tests():
    out=[]
    for m in range(4,20):
        a,b=win(m,4096)
        assert b-a<=F(1,4096)
        assert tst(m,a) in ("strict","equal")
        assert tst(m,b) in ("fail","equal")
        out.append((m,a,b))
    assert tst(5,F(4,3))=="strict"
    assert tst(6,1)=="strict" and tst(6,F(6,5))=="fail"
    assert tst(7,1)=="fail"
    # Same prior radius ratio 8:9, a direct rational-square sign certificate.
    lo,hi=root(F(145))
    assert 1740-144*hi>0
    # Independent high-precision numerical check of the population envelope,
    # a smoke check in addition to each exact grid enclosure.
    with localcontext() as ctx:
        ctx.prec=50
        dec=lambda x:Decimal(x.numerator)/Decimal(x.denominator)
        for m,a,b in out:
            if m<6:
                continue
            p,q=m//2,m-m//2
            for t,islo in ((a,True),(b,False)):
                v=dec(t)
                s=2/(2-v)
                S=2**(v-1)*((1-Decimal(1)/p)**s+(1-Decimal(1)/q)**s)**(1/s)
                assert (S<=1) if islo else (S>=1)
    return out


def main():
    a=exact_models()
    b=front_tests()
    e=exponent_tests()
    print(a,"exact weighted block identities;",b,"radius/front comparisons.")
    print(len(e),"certified exponent grid enclosures; m=7:",e[3][1:],
          "m=9:",e[5][1:])
    print("Genuine radius transition, non-CAT(0) complete-split,",
          "and prior true 8:9 seven-point controls passed.")


if __name__=="__main__":
    main()
