"""Author replay for #604. Run next to rank_checksum.py."""
from fractions import Fraction as F
from itertools import product
from random import Random
from collections import defaultdict

from rank_checksum import (
    table,rank_primitive,rank_range,rank_score,rank_deficit,cdf_scale,
    moment_scale_bound,scale_bound_components,tail_bound_components,
    best_tail_bound,component_leq,
)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def project(A,u):
    return table((dot(x,u),w) for x,w in A)


def axes(d):
    return [tuple(int(j==k) for j in range(d)) for k in range(d)]


def joint_costs(A,W,Ts,beta):
    """Explicit uniform rank of checksum S, with arbitrary tie ordering."""
    A=sorted(A,key=lambda x:(dot(W,x[0]),x[0]))
    marginal=[0]*len(W)
    cross=[F(0)]*len(W)
    j=[0]*len(Ts)
    R=[T[0][1] for T in Ts]
    start=F(0)
    for y,m in A:
        block=start
        start+=m
        for i,x in enumerate(y):
            cross[i]+=x*(rank_primitive(start,beta)-rank_primitive(block,beta))
        while m:
            z=min(m,*R)
            for i,x in enumerate(y):
                marginal[i]+=z*abs(x-Ts[i][j[i]][0])
                R[i]-=z
                if not R[i]:
                    j[i]+=1
                    if j[i]<len(Ts[i]):
                        R[i]=Ts[i][j[i]][1]
            m-=z
    return tuple(marginal),tuple(cross)


def w1(T1,T2):
    (l,r),(a,b)=[tuple(map(list,zip(*T))) for T in (T1,T2)]
    i=j=0
    z=0
    while i<len(l):
        w=min(r[i],b[j])
        z+=w*abs(l[i]-a[j])
        r[i]-=w; b[j]-=w
        if not r[i]:
            i+=1
        if not b[j]:
            j+=1
    return z


def observer(T,e,jump):
    T=list(T)
    x,w=T[0]
    keep=e/jump
    assert 0<keep<w
    T[0]=(x,w-keep)
    T.append((x+jump,keep))
    return table(T)


def main():
    rng=Random(6042026)
    prim=0
    for k in range(1,230):
        u=F(k,230)
        assert rank_primitive(u)==(u*u-u)/2
        for b in [F(6,5),F(3,2),F(19,10)]:
            f=rank_primitive(u,b)
            assert f==rank_primitive(1-u,b) and f<0
            prim+=1
    mass=0
    for d in range(2,8):
        I=axes(d)
        col=(F(1),)*d
        for k in range(16):
            W=tuple(F(j,d*(d+1)//2) for j in range(1,d+1))
            lumps=[rng.randint(1,30) for _ in range(9)]
            A=[(tuple(F(rng.randint(-9,11),rng.randint(1,7)) for _ in I),
                 F(l,sum(lumps))) for l in lumps]
            Ts=[project(A,a) for a in I]
            S=project(A,W)
            for b in (1,F(3,2),F(19,10)):
                D=rank_deficit(Ts,S,W,b)
                each,cross=joint_costs(A,W,Ts,b)
                Di=[rank_score(T,b)-u for T,u in zip(Ts,cross)]
                assert min(Di)>=0 and D==dot(W,Di)
                scale=[cdf_scale(T,b) for T in Ts]
                for C,h,T in zip(each,Di,scale):
                    assert C*C<=4*b*h*T
                a,r=scale_bound_components(D,scale,col,W,beta=b)
                assert a==0 and sum(each)**2<=r
                radii=[F((i+1)%5,3) for i in range(d)]
                eps=F(1,50)
                Tz=[observer(T,eps,10**6+1) for T in Ts]
                Sz=observer(S,eps,10**6+13)
                Do=rank_deficit(Tz,Sz,W,b)
                assert abs(Do-D)<=2*rank_range(b)*eps
                ez,_=joint_costs(A,W,Tz,b)
                a,r=tail_bound_components(Tz,Sz,col,W,radii,beta=b,noise=eps)
                z=max(F(0),sum(ez)-a)
                assert z*z<=r
                mass+=1
    sharp=outliers=0
    for j in range(3,10):
        n=2**j
        vals=[F(2*i+1,2*n) for i in range(n)]
        h=F(2,n)
        actual=[((x,(y if 0<=y<=1 else -y if y<0 else 2-y)),F(1,2*n))
                for x in vals for y in (x-h,x+h)]
        W=(F(1,2),F(1,2))
        Ts=[project(actual,a) for a in axes(2)]
        assert Ts[0]==Ts[1]==tuple((x,F(1,n)) for x in vals)
        S=project(actual,W)
        full=w1(Ts[0],S)
        assert full==h*h/4
        lb=sum(m*abs(x-y)/2 for (x,y),m in actual)
        assert lb>=h*(1-h)/2
        for b in (1,F(3,2),F(19,10)):
            D=rank_deficit(Ts,S,W,b)
            assert 0<D<=rank_range(b)*full
        sharp+=1
    for j in range(2,29):
        m=F(1,1<<j)
        r=1/m
        A=[((0,0),1-2*m),((r,2*r),m),((2*r,r),m)]
        W=(F(1,2),F(1,2))
        Ts=[project(A,a) for a in axes(2)]
        assert all(sum(x*w for x,w in T)==3 for T in Ts)
        S=project(A,W)
        D=rank_deficit(Ts,S,W,1)
        assert D==m/2
        # Matching the two upper corners cannot cost less than 2m*r=2.
        assert w1(Ts[0],S)==1
        outliers+=1
    moments=0
    for k in range(1,16):
        M=F(k,7)
        T=table([(-M,F(1,4)),(0,F(1,2)),(M,F(1,4))])
        B=moment_scale_bound(M,2,F(3,2),F(7,12))
        assert B>=cdf_scale(T,F(3,2))
        moments+=1
    sweeps=0
    for d in range(2,5):
        I=axes(d)
        for j in range(9):
            A=[(tuple(rng.randrange(-5,10) for _ in range(d)),F(1,5)) for i in range(5)]
            W=(F(1,d),)*d
            T=[project(A,u) for u in I]
            S=project(A,W)
            centers=[F(i-1,3) for i in range(d)]
            col=[F(i+1,j+1) for i in range(d)]
            e=F(j%3,10)
            b=F(3,2)
            R,a,y=best_tail_bound(T,S,col,W,centers=centers,beta=b,noise=e)
            assert (a,y)==tail_bound_components(T,S,col,W,R,centers=centers,beta=b,noise=e)
            K=[{0}|{abs(x-z) for x,m in t} for z,t in zip(centers,T)]
            for r in product(*K):
                test=tail_bound_components(T,S,col,W,r,centers=centers,beta=b,noise=e)
                assert component_leq((a,y),test)
            sweeps+=1
    print(f"{prim} dyadic primitive symmetries; {mass} exact and noisy rank checks "
          f"with extreme outliers; {sharp} reflecting sharp; {outliers} first-moment-only "
          f"rank-deficit counterexamples; {moments} rational moment bounds; {sweeps} cutoff sweeps vs brute")


if __name__=="__main__":
    main()
