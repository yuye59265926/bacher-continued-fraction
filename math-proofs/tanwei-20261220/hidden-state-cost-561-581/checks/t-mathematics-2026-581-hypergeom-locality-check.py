"""Author replay for #581. Run next to hypergeom_locality.py."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
from math import prod,comb
from hypergeom_locality import (weight,expand,invert,quadratic,arity_threshold,arity_minimum,optimum,
                                size_sum,budget_window,threshold_minimum,periodic_components)


def main():
    rng=Random(13831)
    cnt=0
    for m in range(1,11):
        for r in range(m+1):
            a=tuple(F(rng.randrange(-10,11),9) for j in range(r+1))
            h=expand(m,a)
            assert invert(h,r)==a
            for j in range(m+1):
                brute=F(0)
                for S in combinations(range(m),r):
                    brute+=a[sum(x<j for x in S)]/comb(m,r)
                assert brute==h[j] and sum(weight(m,r,j,z) for z in range(r+1))==1
                cnt+=1
    try:
        invert(quadratic(5,F(1,3)),1)
    except ValueError:
        pass
    else:
        raise AssertionError("accepting degree two in degree one")
    print(cnt,"direct local subsets and triangular inverse controls")
    count=0
    for m in range(2,21):
        for r in range(2,m+1):
            e0=arity_threshold(m,r)
            if e0:
                assert min(invert(quadratic(m,e0/2),r))<0
                assert min(invert(quadratic(m,e0),r))==0
            assert min(invert(quadratic(m,e0+F(1,100)),r))>0
            for eps in (F(1,100),F(1,4),F(1,2),F(1)):
                E,f,a=optimum(m,r,eps)
                assert all(x>=0 for x in a)
                assert expand(m,a)==f
                assert min(invert(quadratic(m,eps),r))>=0 if arity_minimum(m,eps)<=r else E>0
                if E:
                    assert (1+E)*eps==(1-F(r,m))*(1-E)*(1+eps)
                    assert a[1]==0
                count+=1
    print(count,"quadratic arity/optimal-error sharp certificate cases")
    ps=(23,29,31,37)
    assert size_sum(ps,2)==5350 and size_sum(ps,3)==105000
    assert budget_window(ps,2)==(5351,20676)
    assert budget_window(ps,3)==(105001,765048)
    assert threshold_minimum(ps)==(F(1,3),105000,105001)
    assert prod(ps)==765049
    assert optimum(4,2,F(1,4))[0]==F(3,7) and optimum(4,3,F(1,4))[0]==F(1,9)
    calls=0
    for ps in ((3,5,7),(3,5,7,11)):
        m=len(ps)
        eps=F(1,4)
        for r in range(2,m+1):
            E,f,a=optimum(m,r,eps)
            comps=list(periodic_components(ps,a))
            assert sum(d for S,d,x in comps)==size_sum(ps,r)
            for n in range(-50,201):
                j=sum(n%p==0 for p in ps)
                b=sum(x[sum(n%p==0 for p in S)] for S,d,x in comps)
                assert b==f[j] and abs(b/quadratic(m,eps)[j]-1)<=E
                calls+=1
    print(calls,"CRT compressed cover checks; exact four-prime budget/slit arithmetic")

if __name__=="__main__":
    main()
