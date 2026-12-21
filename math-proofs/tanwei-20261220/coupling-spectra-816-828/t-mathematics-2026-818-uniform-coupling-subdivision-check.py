#!/usr/bin/env python3
"""Author cold replay for uniform-margin subdivision and excess #818."""
from fractions import Fraction as Q
from itertools import product
from math import acos,asin,cos,pi,sin,sqrt
from pathlib import Path
from random import Random
from runpy import run_path

T=run_path(str(Path(__file__).with_name("t-tool-2026-uniform-coupling-subdivision.py")))
norm,cert,sub,bal,lower,resp,bracket=[T[k] for k in
 ("norm","contraction_certificate","subdivide","balanced_pairs",
  "subdivided_gap_lower","path_response","gap_bracket")]
rng=Random(818341)


def exact_gap_cmp(P,x):
    M=norm(P)
    m=len(M)
    A=[[(1-x)*(i==j)-sum(a*b for a,b in zip(M[i],M[j]))
        for j in range(m)] for i in range(m)]
    S=[[A[i][j]-A[i][-1]-A[-1][j]+A[-1][-1]
        for j in range(m-1)] for i in range(m-1)]
    zero=False
    for i in range(m-1):
        d=S[i][i]
        if d<0:
            return -1
        if not d:
            if any(S[i][j] for j in range(i+1,m-1)):
                return -1
            zero=True
        else:
            for j in range(i+1,m-1):
                for k in range(j,m-1):
                    S[k][j]=S[j][k]=S[j][k]-S[i][j]*S[i][k]/d
    return 0 if zero else 1


def base_complete(d):
    return tuple(product(range(d),repeat=2))


def base_complement(b):
    return tuple((i,j) for i,j in product(range(b),repeat=2) if i!=j)


examples=[(b,base_complete(b),Q(0)) for b in (2,3,4)]
examples += [(b,base_complement(b),Q(1,b-1)) for b in (3,4,5)]
en=0
for b,E,nu in examples:
    d=len(E)//b
    for s in range(3 if b<4 else 2):
        P,L=sub(b,E,(s,)*len(E))
        m=len(P)
        assert set(L)=={2*s+1}
        assert sum(x>0 for row in P for x in row)==2*m+(d-2)*b
        x,y=bracket(d,s,nu,21)
        assert exact_gap_cmp(P,x)>=0 and exact_gap_cmp(P,y)<=0
        if x!=y:
            assert exact_gap_cmp(P,x)==1 and exact_gap_cmp(P,y)==-1
        if s==1 and not nu:
            assert x< Q(d-1,d*d) <y or x==y==Q(d-1,d*d)
        en+=1

va=0
for _ in range(52):
    b,E,nu=rng.choice(examples)
    d=len(E)//b
    s=rng.randrange(0,13)
    A=bal(len(E),s)
    B=tuple(A[i] for i in rng.sample(range(len(E)),len(E))) if _%2 else tuple(
        s if i==_ % len(E) else 0 for i in range(len(E)))
    P,L=sub(b,E,B)
    m=len(P)
    assert m==b+s
    assert exact_gap_cmp(P,lower(d,max(L),1-nu))>=0
    R=cert(P)
    if R["kind"]=="chains":
        assert sum(len(p)-1 for p in R["chains"])==2*m+(d-2)*b
        assert len(R["chains"])<=3*R["excess"]
        assert exact_gap_cmp(P,R["bound"])<=0
        if R["vector"] is not None:
            M=norm(P)
            v=R["vector"]
            assert sum(v)==0 and R["gamma"]==sum(M[i][j]*(v[i]-v[m+j])**2
                for i,j in product(range(m),repeat=2))/sum(x*x for x in v)
    else:
        assert R["kind"]=="cycle" and d==2
    va+=1

trig=0
for d in range(2,8):
    for s in range(1,7):
        a=Q(1,d)
        b=1-a
        for j in range(1,5):
            mu=Q(1)-Q(j,1000*(2*s+1)**2)
            r=resp(d,s,mu)
            z=asin(sqrt(float((1-mu*mu)/(4*a*b))))
            assert abs(float(r)-float(mu)*cos((2*s+1)*z)/cos(z))<1e-11
            trig+=1

ap=0
for d in (3,4,5):
    for nu in (Q(0),Q(1,3),Q(8,9)):
        s=45
        ell=2*s+1
        x,y=bracket(d,s,nu,38)
        z=4*(d-1)/d**2*acos(float(nu))**2
        assert abs(float((x+y)/2)*ell*ell/z-1)<0.001
        ap+=1

D=tuple(tuple(Q(1,5) if i==j else Q(0) for j in range(5)) for i in range(5))
assert cert(D)["kind"]=="disconnected" and cert(D)["bound"]==0 and exact_gap_cmp(D,0)==0
# Test the general chain certificate also on a connected four-regular full support.
m=4
H=tuple((Q(1,m*m),)*m for _ in range(m))
assert cert(H)["kind"]=="chains" and cert(H)["bound"]==1 and exact_gap_cmp(H,1)==0
theta,theta_bracket=T["theta"],T["theta_gap_bracket"]
th=0
for d in (3,4,5):
    for s in (1,2,4):
        P=theta(d,s)
        m=len(P)
        assert sum(x>0 for row in P for x in row)==2*m+d-2
        x,y=theta_bracket(d,s,24)
        assert exact_gap_cmp(P,x)>=0 and exact_gap_cmp(P,y)<=0
        if s==1:
            assert exact_gap_cmp(P,1-Q(d-1,d)**2)==0
        th+=1
x,y=theta_bracket(3,110,40)
m=331
assert abs(float((x+y)/2)*m*m/(2*pi*pi)-1)<.008
print(f"PASS {en} exact equal-length spectral brackets, {va} irregular subdivisions, "
      f"{trig} Chebyshev comparisons, {ap} base limiting constants, {th} theta brackets plus limit, two support controls")
