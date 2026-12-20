"""Author replay for #628/A151. Standard library, exact Fraction checks."""
from fractions import Fraction as F
from random import Random
from jacobi_projective_af import parameters, normalized_multipliers, transfer_peak_normalized, mixed_af_budget

def independent_integral(a,b,q,n,kind):
    # Hypergeometric polynomial in s=1-t expanded term by term.
    # The moments are from the tilted Beta law, not the closed multiplier.
    p=F(1);moment=F(1);total=F(1)
    c=a+q if kind=="chord" else a
    for j in range(n):
        p*=F(j-n)*(n+a+b-1+j)/((a+j)*(j+1))
        moment*=(c+j)/(a+b+q+j)
        total+=p*moment
    return total

def prod(v):
    z=F(1)
    for x in v:z*=x
    return z

def main():
    moments=0; ratios=0
    for field in ("R","C"):
        for D in (2,3,4,5,8):
            a,b=parameters(D,field)
            for alpha in (F(1,3),F(1),F(7,4)):
                q=alpha/2
                vals=normalized_multipliers(D,field,alpha,20)
                for n,(c,d) in enumerate(vals):
                    assert c==independent_integral(a,b,q,n,"chord")
                    assert d==independent_integral(a,b,q,n,"cosine")
                    moments+=2
                    if n:
                        assert c<0 and d*d/(-c)<=transfer_peak_normalized(D,field,alpha)
                        if n==1:assert d*d/(-c)==transfer_peak_normalized(D,field,alpha)
                        else:
                            u,v=vals[n-1]
                            assert d*d/(-c)<v*v/(-u)
                        ratios+=1
    rng=Random(628);mixed=0
    for D in range(2,8):
        for alpha in (F(1,3),F(1),F(7,4)):
            a,b=parameters(D,"C");k=a/(a+alpha/2)
            for case in range(10):
                p=[rng.randrange(1,12) for _ in range(D)]
                q=[rng.randrange(1,12) for _ in range(D)]
                p=[F(i,sum(p)) for i in p];q=[F(i,sum(q)) for i in q]
                pp=1-sum(x*x for x in p);pq=1-sum(x*y for x,y in zip(p,q))
                qq=1-sum(x*x for x in q)
                B=mixed_af_budget(k,pp,pq,qq)
                assert B["energy"]==sum((x-y)**2 for x,y in zip(p,q))
                assert B["lower"]<=B["deficit"]<=B["upper"]
                mixed+=1
    # Pure directions attain exact quadratic minimal-energy lower budget.
    k=F(4,5)
    for t in (F(1,3),F(1,10),F(1,50),F(1)):
        B=mixed_af_budget(k,0,t,0)
        assert B["deficit"]==B["lower"]==B["energy"]**2/4
    # Uniform comparison attains the upper energy coefficient exactly.
    B=mixed_af_budget(F(4,5),F(2,3),F(4,5),F(4,5))
    assert B["deficit"]==B["upper"]==B["lower"]
    # Full complex 3-column volume for axis laws, exact Haar-fill constants.
    # For projection to complex one-line beta(1,2), E sqrt(t)=8/15.
    h=F(8,15);a0=h*k; r=F(3,5);p=(r,(1-r)/2,(1-r)/2)
    a2=h*(1-sum(x*x for x in p));a3=6*prod(p)
    assert a0==F(32,75) and a3<=a2*a2/a0<a2<a0
    print(f"{moments} exact Jacobi/Beta integrals; {ratios} transfer-ratio checks")
    print(f"{mixed} axis mixed AF budgets; 4 pure controls; 1 uniform control; 1 full-volume axis comparison")

if __name__=="__main__":main()
