"""Cold replay #889: same-directory A412, plus A411 for four exact cross-checks."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from math import exp,log,sqrt
from random import Random

D=Path(__file__)
T=run_path(str(D.with_name("t-tool-2026-log-star-density-bracket.py")))
V=run_path(str(D.with_name("t-tool-2026-star-variance-sharpness.py")))
k=T['KAPPA']
def residual_test():
    rng=Random(889); ntest=0
    for _ in range(200):
        n=rng.randint(2,30)
        xs=[F(rng.randint(-17,17),7) for i in range(n)]
        z=F(rng.randint(-20,20),19); tau=F(rng.randint(1,15),19)
        ws=[F(rng.randint(0,50)) for i in range(n)]
        if not sum(ws):continue
        u=[x/sum(ws) for x in ws]
        c=[(x-z)**2 for x in xs]; p=[max(F(0),tau-x)/4 for x in c]
        E=2*sum(r*r for r in u)+sum(x*r for x,r in zip(c,u))
        lower=tau-2*sum(v*v for v in p)
        rem=2*sum((v-r)**2 for v,r in zip(p,u))+sum(max(F(0),x-tau)*r for x,r in zip(c,u))
        assert E-lower==rem
        ntest+=1
    return ntest

def main():
    print("exact rational parabolic residual checks",residual_test())
    for n in (7,11,17,23):
        aa=[1+F(2*i+1,2*n) for i in range(n)]
        xs=[log(float(a)) for a in aa]
        W,sharp,rows=V['sharpness_certificate'](aa)
        assert sharp
        qlo,_,_=T['patch'](xs,log(1.6),1.6,True)
        qhi,_,_=T['upper_from_cdf'](xs,qlo,.5/n,lambda x:min(2.,exp(x)),1.8,True)
        assert qlo<=float(W)+1.e-11<=qhi+2.e-11
    print("4 small actual sharp values from exact A411 cross-checked")
    for n in (512,4096,32768,262144):
        out=[]
        for ex,physical in [(None,True),(-k/2,True),(None,False)]:
            lo,hi,limit,m,z=T['increasing_demo'](n,ex,physical)
            assert lo<=hi and lo<=limit<=hi and m>=3
            assert hi-lo<1
            out.append((lo,hi,limit,m))
        if n>=4096:
            assert out[2][1]<out[0][0]  # false cap genuinely differs at finite n.
        if n>=32768:
            assert out[0][1]<out[1][0]  # the single shorter leaf changes finite bracket.
        print("n",n,"true / one extra / algebraic",out)
    for n in (49,400,800):
        xs,e=T['increasing_quantiles'](n,-k/2)
        F0=lambda x:0 if x<=0 else (1 if x>=2 else (2*x+x*x)/8)
        assert max(max(abs((i+1)/len(xs)-F0(x)),abs(i/len(xs)-F0(x)))
                   for i,x in enumerate(xs))<=e+1.e-14
    print("CDF supremum exact-grid envelope sanity and separated finite brackets pass")

if __name__=="__main__":main()
