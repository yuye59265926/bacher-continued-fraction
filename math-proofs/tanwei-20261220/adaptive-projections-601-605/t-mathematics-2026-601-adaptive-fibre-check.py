"""Author replay for #601. Keep next to adaptive_fibre_witness.py.
Run: python t-mathematics-2026-601-adaptive-fibre-check.py
"""
import random
from fractions import Fraction as F
from adaptive_fibre_witness import (
    dot, norm, projective_gap, affine_solve, tube_extreme,
    largest_strict_bins, witness, one_extra_witness, verify,
)


def axis(d,i):
    return tuple(F(int(j==i)) for j in range(d))


def unit(x):
    t=max(F(1),sum(map(abs,x)))
    return tuple(F(z)/t for z in x)


def fixed(rows):
    return lambda eps,h: rows[len(h)] if len(h)<len(rows) else None


def validate(w,pol,d,r):
    assert verify(w,pol)
    assert len(w.rows)<=d+r
    assert d-len(affine_solve(w.rows,[0]*len(w.rows),d)[1])==w.rank
    assert projective_gap(*w.pair)>=2*(1-w.eps) or not w.trace
    assert projective_gap(*w.pair)>=2*w.eps


def main():
    rg=random.Random(6012026)
    count=0
    for n in range(2,8):
        for _ in range(18):
            a=tuple(rg.randrange(-4,5) for i in range(n))
            if not norm(a):
                continue
            c=(a[1],-a[0])+(0,)*(n-2)
            rho,v=tube_extreme([a],c)
            # Independent dual formula: min_t ||c-ta||_1, attained at a break.
            exact=min(sum(abs(x-F(c[j],a[j])*y) for x,y in zip(c,a))
                      for j in range(n) if a[j])
            assert rho==exact==dot(c,v) and not dot(a,v) and norm(v)<=1
            count+=1
    caps=0
    for d in range(2,40):
        for r in range(1,d):
            K=largest_strict_bins(d,r)
            M=1<<(d-1)
            assert K**r<M<=(K+1)**r
            if K>=3*r-1:
                e=F(r,K-r+1)
                assert e<=F(1,2) and ((1-e)/e*3*r)**r>=M
            caps+=1
    ones=0
    for d in range(2,10):
        E=[axis(d,i) for i in range(d)]
        zero=tuple(F(0) for _ in E)
        families=[[],[zero]*(d+1), E, [zero]+E, E+[zero]]
        for k in range(1,d):
            families.extend((E[:k]+[E[0]]+E[k:],E[:k]+[E[0]]*2+E[k:]))
        for _ in range(9):
            v=unit(tuple(rg.randrange(-15,16) for i in range(d)))
            families.append(E+[v])
        # Arbitrarily bad first-matrix condition number.
        for scale in [2,10**3,10**12]:
            A=[E[0]]+[unit(tuple(x+F(y,scale) for x,y in zip(E[0],e))) for e in E[1:]]
            families.append(A+[E[-1]])
        for rows in families:
            pol=fixed(rows)
            w=one_extra_witness(pol,d)
            validate(w,pol,d,1)
            assert projective_gap(*w.pair)/(2*w.eps)>=2**d-3
            ones+=1
    adapt=0
    stalls=0
    for d in range(5,10):
        E=[axis(d,i) for i in range(d)]
        for r in range(1, min(d,4)):
            for split in range(0,d+1):
                for seed in range(3):
                    # Recompute deterministic branches from the exact transcript.
                    # After initial axes, queries may be in their span; later
                    # axis queries become available and depend on the branch.
                    def pol(eps,h):
                        j=len(h)
                        if j<split:
                            return E[j]
                        if j<split+r:
                            k=max(split,1)
                            old=E[:k] if split else [tuple(F(0) for _ in E)]
                            rr=random.Random(seed+77*j+sum(
                                 z.numerator+13*z.denominator for z in h))
                            c=[rr.randrange(-6,7) for _ in old]
                            return unit(tuple(sum(t*u[i] for t,u in zip(c,old))
                                              for i in range(d)))
                        idx=j-r
                        if idx<d:
                            # Permute the unused coordinates based on an early
                            # report, with all axes still new on this branch.
                            flip=bool(h[split].numerator%2)
                            return E[(d-1-(idx-split)) if flip else idx]
                        return None
                    w=witness(pol,d,r)
                    validate(w,pol,d,r)
                    if r==1:
                        validate(one_extra_witness(pol,d),pol,d,r)
                    adapt+=1
    E=[axis(8,i) for i in range(8)]
    mixed=[]
    for e in E[1:]:
        mixed.extend((e,tuple((a+b)/2 for a,b in zip(e,E[0]))))
    pol=fixed([E[0]]+mixed)
    w=witness(pol,8,2)
    validate(w,pol,8,2)
    assert w.rank<8 and len(w.trace)<len(w.rows)
    stalls+=1
    # Explicit ask-reply policy changes row after an actually noisy response.
    d=6
    E=[axis(d,i) for i in range(d)]
    def tree(e,h):
        j=len(h)
        if j<3:
            return E[j]
        if j==3:
            return unit((1,2,3,0,0,0))
        if j<7:
            return E[(6-(j-3)) if h[3]==1 else j-1] if j<7 else None
        return unit((0,0,1,3,2,1)) if h[3]!=1 else unit((1,2,-1,0,3,0))
    w=witness(tree,d,2)
    validate(w,tree,d,2)
    assert w.gaps[3]!=1
    print(f"{count} cube extrema; {caps} integer budgets; {ones} one-extra; "
          f"{adapt} adaptive schedules; {stalls} overspend and 1 switched branch")


if __name__=="__main__":
    main()
