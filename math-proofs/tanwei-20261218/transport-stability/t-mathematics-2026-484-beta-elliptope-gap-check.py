#!/usr/bin/env python3
"""TV #484: exact quartics, transport gap, and a 15-direction moment control."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import isqrt
from quartic_projection_gap import certificate, example, add, mul

def pd_factor(M):
    M=[list(map(F,row)) for row in M]
    n=len(M);out=[]
    for j in range(n):
        v=M[j][j]
        assert v>0
        out.append(v)
        for i in range(j+1,n):
            for k in range(j+1,n):
                M[i][k]-=M[i][j]*M[j][k]/v
    return out

def moment15():
    r=5; Z=(0,)*r
    one={Z:F(1)}
    keys=list(sorted({(t.count(0),tuple(sorted(t.count(i) for i in range(1,5))))
                      for t in product(range(5),repeat=4) if t.count(0)%2==0}))
    # Y^4,Y^3Y',Y²Y'²,Y²Y'Y'',Y1Y2Y3Y4; X²Y²,X²YY';X^4.
    a,c,d,u,v=map(F,("2.514","0.871","0.401","0.251","-0.01"))
    e=(4*a+36*c-32)/24; b=3*(e-d)
    z=F(9,4)
    x=2*(1+z)**2-6*z*u-z*z*a
    moments=dict(zip(keys,(a,b,c,d,e,u,v,x)))
    def E(P):
        accum=F(0)
        for ex,w in P.items():
            if sum(ex)%2 or ex[0]%2: continue
            if sum(ex)<4:
                m=int(sum(ex)==0 or 2 in ex)
            else: m=moments[ex[0],tuple(sorted(ex[1:]))]
            accum+=w*m
        return accum
    rows=[[0,1,*s] for s in product((-1,1),repeat=3) if s!=(1,1,1)]
    for i in range(1,5):
        for s in (-1,1):
            row=[0]*5; row[0]=2;row[i]=3*s;rows.append(row)
    lin=[{tuple(int(i==j) for i in range(r)):F(1)} for j in range(r)]
    mons=[mul(a,b) for a,b in combinations_with_replacement(lin,2)]
    H=[[E(mul(a,b))-E(a)*E(b) for a in mons] for b in mons]
    pd_factor(H)
    supports=[]
    for row in rows:
        B={next(iter(lin[j])):F(v) for j,v in enumerate(row) if v}
        L2=mul(B,B);n2=sum(v*v for v in row)
        assert E(L2)==n2 and E(mul(L2,L2))==2*n2*n2
        S=add({Z:F(4*n2)},L2,-1)
        L=[[E(mul(S,mul(a,b))) for a in lin] for b in lin]
        pd_factor(L)
        supports.append(S)
    for x,y in combinations_with_replacement(supports,2):
        assert E(mul(x,y))>0
    return len(rows),len(mons),len(supports)*(len(supports)+1)//2

def quartic16():
    r=5;Z=(0,)*r
    L=[{tuple(int(i==j) for i in range(r)):F(1)} for j in range(r)]
    one={Z:F(1)}
    x=L[0];x2=mul(x,x); S={}
    for y in L[1:]:add(S,mul(y,y))
    T={k:v/2 for k,v in S.items()}
    p=add(dict(x2),one,-1);q=add(dict(T),one,-2)
    P=add({},mul(add(dict(p),q,3),add(dict(p),q,3)),3)
    add(P,mul(add(dict(p),q,F(9,2)),add(dict(p),q,F(9,2))),2)
    add(P,mul(x2,S),F(9,2))
    actual={Z:F(347)}
    for ss in product((-1,1),repeat=3):
        y={}
        for s,l in zip((1,*ss),L[1:]):add(y,l,F(s,2))
        y2=mul(y,y)
        add(actual,y2,-F(366,8));add(actual,mul(y2,y2),F(90,8))
    for y in L[1:]:
        # The sqrt(3) terms cancel after averaging the plus/minus pair.
        y2=mul(y,y)
        add(actual,x2,-F(328,16));add(actual,y2,-F(3*328,16))
        add(actual,mul(x2,x2),F(80,64))
        add(actual,mul(x2,y2),F(18*80,64))
        add(actual,mul(y2,y2),F(9*80,64))
    assert P==actual
    assert F(80+90)*2-328-366+347==-7
    assert 64*F(19,56)<25
    assert 8*(45**2*5-4*45*F(183,2)+F(183,2)**2
              +40**2*5-4*40*82+82**2)==29050
    assert F(171,32)+F(1642,1024)<7 and 171**2>29050

def sqrt_band(q,digits=6):
    v=10**digits
    k=isqrt(q.numerator*v*v//q.denominator)
    return F(k,v), F(k+1,v)
def div(a,b):
    assert min(a)>0 and min(b)>0
    return a[0]/b[1],a[1]/b[0]
def run():
    quartic16()
    a,b,c=moment15()
    A=example(); ans=certificate(**A)
    assert ans["expected_witness_deficit"]==F(133,243)
    assert ans["squared_residual_lower"]==F(231,262144)
    try:
        bad=A.copy(); bad["constant"]+=1
        certificate(**bad)
    except ValueError: pass
    else: raise AssertionError("broken SOS not detected")
    for m in (3,4):
        s=sqrt_band(F(6,m))
        K=(4+F(2,m)-2*s[1],4+F(2,m)-2*s[0])
        f=sqrt_band(F(3*m,2))
        z=div((K[0]-1,K[1]-1),(f[0]-K[1],f[1]-K[0]))
        v=div(sqrt_band(F(6*m)),(3*z[0],3*z[1]))
        y=(F(3*m,2)+F(3,2)*v[0]-m*K[1]/2,
           F(3*m,2)+F(3,2)*v[1]-m*K[0]/2)
        assert 1+v[1]/m < y[0] <= y[1] < m+v[0]
    print("Exact irrational-tilt quartic identity and transport gap > 1/262144.")
    print("One deleted-sign 15-line control:",a,"directions,",b,"quadratic monomials,",c,"pair support products.")
    print("Rational SOS reader passed its example and rejected a modified identity; both moment thresholds have a separate attainability control.")
if __name__=="__main__":
    run()
