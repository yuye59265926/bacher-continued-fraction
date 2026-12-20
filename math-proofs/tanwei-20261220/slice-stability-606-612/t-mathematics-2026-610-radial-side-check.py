"""Author replay for #610: exact algebra and finite toy certificates."""
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt
from random import Random

from radial_side import (
    hats,hat_value,spherical_angle_pair,with_common_angles,
    saturated_kernel,finite_side_pair,
)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def part(A,row,k):
    return tuple(sum(w*max(F(0),s*dot(x,row))**k for x,w in A) for s in (-1,1))


def rad(x):
    z=F(sum(t*t for t in x))
    a,b=isqrt(z.numerator),isqrt(z.denominator)
    assert a*a==z.numerator and b*b==z.denominator
    return F(a,b)


def sides(A,f):
    out=defaultdict(F)
    for x,w in A:
        s=rad(x)
        if s:
            out[tuple(t/s for t in x)]+=w*f(s)
    return tuple(sorted((u,w) for u,w in out.items() if w))


def main():
    rg=Random(6102026)
    hats_ok=angles=0
    for K in range(2,33):
        for a,b in ((-9,19),(F(1,3),F(4,5))):
            H=hats(a,b,K)
            for j in range(19):
                s=a+(b-a)*F(j,18)
                w=[hat_value(s,t,h) for t,h in H]
                assert sum(w)==1 and sum(x>0 for x in w)<=2
                hats_ok+=1
    for k in range(1,14):
        V,W=spherical_angle_pair(k,3)
        A,B=with_common_angles(k,3)
        for P in (V,W,A,B):
            assert sum(m for u,m in P)==1
            assert all(dot(u,u)==1 for u,m in P)
            assert all(sum(m*u[j] for u,m in P)==0 for j in range(3))
        for i in range(29):
            raw=[rg.randrange(-11,12) for _ in range(3)]
            t=tuple(F(x,max(1,sum(map(abs,raw)))) for x in raw)
            assert part(V,t,k)==part(W,t,k)==tuple(
               2*x-y for x,y in zip(part(A,t,k),
                   part([((0,1,0),F(1,4)),((0,-1,0),F(1,4)),
                         ((F(3,5),F(-4,5),0),F(1,4)),
                         ((F(-3,5),F(4,5),0),F(1,4))],t,k)))
            angles+=1
        for P,Q in ((V,B),(W,A)):
            for u,_ in P:
                for v,_ in Q:
                    assert u!=v
    matrices=0
    for n in range(1,32):
        for m in (0,max(0,n//3),n,n+2):
            B=[[F(rg.randrange(-13,14),rg.randrange(1,10)) for j in range(n)] for i in range(m)]
            c=saturated_kernel(B,n)
            assert all(not dot(b,c) for b in B) and max(map(abs,c))<=1
            assert sum(abs(x)==1 for x in c)>=max(0,n-m)
            matrices+=1
    toy=0
    for p in range(1,8):
        for K in range(2,7):
            N=2*K
            R=[[(0,1-F(1,1<<(2*j*p))),(1<<(2*j),F(1,1<<(2*j*p)))] for j in range(N)]
            probes=[lambda r:F(1),lambda r:r**p]
            for j in range(K-2):
                probes.append(lambda r,j=j:r**(j+1)/(1+r**3) - F(2,3))
            A,B,radial,tables,_,c=finite_side_pair(p,R,probes)
            assert sum(w*rad(x)**p for x,w in A)==sum(w*rad(x)**p for x,w in B)==1
            assert sum(abs(s)==1 for s in c)>=K
            assert {x for x,m in radial}=={rad(x) for x,m in A}=={rad(x) for x,m in B}
            for f,tab in zip(probes,tables):
                assert sides(A,f)==sides(B,f)==tab
            toy+=1
    print(f"{hats_ok} hat partition checks; {angles} exact signed moment checks; "
          f"{matrices} cube-kernel checks; {toy} exact radial/angular side-transcript toys")


if __name__=="__main__":
    main()
