"""Author replay #899; exact branch certificates and sparse/dense controls."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path
from random import Random
import runpy

here=Path(__file__).parent
A422=runpy.run_path(str(here/"t-tool-2026-cailliez-finite-sharp.py"))
A421=runpy.run_path(str(here/"t-tool-2026-cailliez-cut-moments.py"))
A420=runpy.run_path(str(here/"t-tool-2026-tree-polynomial-inertia.py"))
check=A422["threshold"]


def bernstein(coeff,a,b):
    d=len(coeff)-1; h=b-a
    t=[sum(coeff[i]*comb(i,j)*a**(i-j)*h**j for i in range(j,d+1))
       for j in range(d+1)]
    return [sum(t[j]*Q(comb(i,j),comb(d,j)) for j in range(i+1))
            for i in range(d+1)]


def fixed_cases():
    # Explicit small-window polynomials, ascending powers.
    C1=(Q(9,8),Q(-27,4),14,-10,2)
    C2=(Q(3,10),Q(-13,5),8,Q(-38,5),2)
    C3=(392,-2520,5265,-3726,729)
    for coeff, endpoints in [(C1,(0,Q(1,2),1)),
            (C2,(0,Q(1,4),Q(1,2),Q(3,4),1)),
            (C3,(0,Q(1,3),Q(1,2),1))]:
        assert all(min(bernstein(coeff,a,b))>0 for a,b in zip(endpoints,endpoints[1:]))
    for c,p,q,m in [(Q(13,10),8,3,11),(Q(7,5),8,4,12),(Q(3,2),9,4,13)]:
        assert (c+2)**2/p+c*c/q<2
        assert 2*c*c*(c+2)>m
    # m=9, p<=5 and p=6; p>=7 already has c^2 N > k.
    c=Q(10,9); k=2/(c+2); eta=c/(4*(c+2)**2)
    C=Q(4,9); a=2-4*(c+1)/5
    assert 0<a<k and C+a*(1-C/k)<4*c*c/9
    a=2-4*(c+1)/6
    assert a+(k-a)**2/(4*eta)<c*c/2
    # m=10 p=5, use outward brackets to avoid algebraic arithmetic.
    l,h=Q(123,100),Q(124,100)
    assert l<check(10)["lo"]<=check(10)["hi"]<h
    assert (2-4*(l+1)/5)-2/(h+2)+2*h/(4*(l+2)**2)<0
    assert 2/(l+2)-l/(4*(h+2)**2)<l*l*Q(2,5)
    assert 2/(l+2)<l*l*Q(5,12)


def counts():
    ct=0
    ev=A422["evaluation"]; sign=A422["surd_compare"]
    for m in range(3,260):
        T=check(m)
        A,d,_=T["surd"]
        matches=[]
        for p in range(1,m):
            B,e=ev(m,p); s=sign(A,d,B,e)
            assert s>=0
            if s==0: matches.append(p)
            ct+=1
        assert tuple(matches)==T["long_counts"]
        assert T["tree_wide"]==(m>=8)
    for s in range(2,80):
        m=2*s*s; t=check(m)
        assert t["lo"]==t["hi"]==s-1 and t["long_counts"]==(s*s+s,)
    return ct


def trees():
    rng=Random(899422)
    for _ in range(200):
        n=rng.randrange(8,27)
        E=[(i,rng.randrange(i),Q(rng.randrange(1,10),rng.randrange(1,6)))
           for i in range(1,n)]
        M=rng.sample(range(n),rng.randrange(8,n+1))
        z={p:Q(rng.randrange(-3,4),rng.randrange(1,5)) for p in M}
        z[M[0]]=-sum(z[p] for p in M[1:])
        if not any(z.values()):z[M[0]],z[M[1]]=Q(1),Q(-1)
        R=A421["cut_moments"](E,z)
        y=R["Y"]/(R["radius"]*R["S"]); N=R["norm2"]/R["S"]**2
        for c in (Q(1,8),Q(1),Q(11,7),Q(6)):
            u=A422["signed_upper"](R["p"],c,y,N)
            real=A421["witness_value"](R,R["radius"]*c)
            assert real/(R["radius"]**2*R["S"]**2)<=u
    # Pseudostar is exactly extremal and positive stars approach from below.
    for m in (8,9,10,11,12,18,24):
        C=check(m,bits=36); p=C["long_counts"][0]; q=m-p
        e=Q(1,10**6); slack=Q(1,1000)
        z={i:Q(1,p) if i<p else Q(-1,q) for i in range(m)}
        E=[("r",i,Q(1) if i<p else e) for i in range(m)]
        assert A421["witness_value"](A421["cut_moments"](E,z),C["lo"]-slack)>0
        assert A420["additive_inertia"](E,range(m),C["hi"])==(m-1,0,0)
        E0=[("r",i,Q(1) if i<p else Q(0)) for i in range(m)]
        if C["lo"]==C["hi"]:
            assert A420["additive_inertia"](E0,range(m),C["lo"])==(m-2,0,1)


def main():
    fixed_cases()
    n=counts()
    trees()
    print("PASS #899:",n,"exact radical comparisons; 78 exact square sizes;",
          "200 trees / 800 cut-bound comparisons, 7 positive-star brackets,",
          "three small-case polynomial bounds and four rational trial signs.")


if __name__=="__main__":
    main()
