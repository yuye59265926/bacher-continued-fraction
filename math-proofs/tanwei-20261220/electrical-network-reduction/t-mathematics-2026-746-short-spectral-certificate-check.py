"""Author replay #746 / A269; run beside the original tool file."""
from fractions import Fraction as F
import importlib.util
from itertools import combinations
from pathlib import Path
from random import Random
import sys

NAME="short_spectral_certificate"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(NAME,
        Path(__file__).with_name("t-tool-2026-short-spectral-certificate.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from short_spectral_certificate import (inertia,local_spectrum,sharp_pendant,
    spectral_certificate,response,short_response)


def count_grounded(A,B,t):
    return inertia([[(1+t)*A[i][j]-B[i][j] for j in range(len(A)-1)]
                    for i in range(len(A)-1)])[2]


def assert_spectral(n,E,B,groups,thresholds,sharp=False):
    a=response(n,E,B)
    b=short_response(n,E,B,groups)
    k=spectral_certificate(n,E,B,groups)
    assert inertia([[y-x for x,y in zip(r,s)] for r,s in zip(a,b)])[2]==0
    for t in thresholds:
        p,q=count_grounded(a,b,t),k.count_above(t)
        assert p<=q
        if sharp:
            assert p==q
    return a,b,k


def checks():
    assert inertia([[0,1,0],[1,0,0],[0,0,0]])==(1,1,1)
    assert inertia([[0,1,1],[1,0,1],[1,1,0]])==(1,0,2)
    s=local_spectrum(3,[(0,1,1),(1,2,1)],[1,1,1])
    assert s.rank==2 and [s.count_above(v) for v in (F(1,4),F(1,3),F(9,10),1)]==[2,1,1,0]
    for j,t in ((1,F(1)),(2,F(1,3))):
        lo,hi=s.bracket(j,20)
        assert lo<=t<=hi and hi-lo<F(1,10000)

    E=[(0,1,4),(1,2,1),(2,3,1),(3,4,1),(4,5,4)]
    a,b,k=assert_spectral(6,E,[0,5],[(1,2),(3,4)],[0,F(4,5),1,F(4,3),2])
    assert b[0][0]/a[0][0]==F(7,3)
    assert all(x.bracket(1,35)[0]<=F(4,3)<=x.bracket(1,35)[1] for x in k.spectra)
    assert count_grounded(a,b,F(4,5))==1

    # Uniform boundary forms close is not relative preservation of each entry.
    t=F(1,1000)
    E=[(0,3,t),(1,3,t),(2,4,1),(3,4,1)]
    a,b,k=assert_spectral(5,E,[0,1,2],[(3,4)],[0,t,2*t,F(1,2)])
    assert -a[0][1]==t*t/(F(1,2)+2*t)
    assert -b[0][1]==t*t/(1+2*t)
    assert F(1,2)<b[0][1]/a[0][1]<F(51,100)
    assert k.count_above(2*t)==0

    rng=Random(746)
    for _ in range(70):
        n=rng.randint(2,6)
        pairs=set((i-1,i) for i in range(1,n))
        avail=list(combinations(range(n),2))
        pairs.update(rng.sample(avail,rng.randrange(len(avail)+1)))
        E=[(i,j,F(rng.randint(1,8),rng.randint(1,4))) for i,j in sorted(pairs)]
        h=[F(rng.randrange(0,7),rng.randint(1,5)) for i in range(n)]
        if not any(h):
            h[0]=1
        m,e,B=sharp_pendant(n,E,h)
        assert_spectral(m,e,B,[tuple(range(n))],[0,F(1,5),F(1,2),1,2,3],True)
    for _ in range(65):
        n=rng.randint(5,9)
        pairs=set((i-1,i) for i in range(1,n))
        avail=list(combinations(range(n),2))
        pairs.update(rng.sample(avail,rng.randrange(min(len(avail),15)+1)))
        E=[(i,j,F(rng.randint(1,7),rng.randint(1,5))) for i,j in sorted(pairs)]
        B=(0,n-1)
        if n==5:
            G=[(1,2)]
        elif n%2:
            B+=(2,)
            G=[(3,4)]
        else:
            G=[(1,2),(3,4)]
        assert_spectral(n,E,B,G,[0,F(1,5),F(3,4),1,2,4])

if __name__=="__main__":
    checks()
    print("#746 / A269: sharp factors, sharp degree doubling, non-entrywise control;")
    print("70 exact pendant spectra and 65 exterior spectral envelope checks passed.")
