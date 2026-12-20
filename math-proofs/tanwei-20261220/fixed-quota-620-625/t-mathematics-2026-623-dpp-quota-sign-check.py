"""Author replay for #623/A146; integer/Fraction only."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
from dpp_quota_sign import endpoint_bad_pair, probe_covariance

def det(a):
    a=[list(map(F,row)) for row in a]; d=F(1)
    for i in range(len(a)):
        nz=next((j for j in range(i,len(a)) if a[j][i]),None)
        if nz is None:return F(0)
        if nz!=i:
            a[i],a[nz]=a[nz],a[i];d=-d
        d*=a[i][i]
        for j in range(i+1,len(a)):
            c=a[j][i]/a[i][i]
            for k in range(i+1,len(a)):a[j][k]-=c*a[i][k]
    return d

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def ortho(x):
    n=len(x); U=[list(map(F,x))]
    for i in range(n):
        v=[F(i==j) for j in range(n)]
        for u in U:
            c=dot(v,u)/dot(u,u)
            v=[s-c*t for s,t in zip(v,u)]
        if any(v):U.append(v)
    return U

def enumerate_projection(p,t,x,y,m):
    # Independent route: size-r principal minors of the actual rank-r kernel.
    n=len(p); rows=ortho(x)+ortho(y)
    K=[[sum(rows[i][k]*rows[j][k]*(p[k] if i<n and j<n else
                  1-p[k] if i>=n and j>=n else t[k]) for k in range(n))
        for j in range(2*n)] for i in range(2*n)]
    lengths=[dot(r,r) for r in rows]
    from math import prod
    hist=[F(0)]*4; total=F(0)
    for X in combinations(range(2*n),n):
        w=det([[K[i][j] for j in X] for i in X])/prod(lengths[i] for i in X)
        assert w>=0
        total += w
        if sum(i<n for i in X)==m:hist[(0 in X)+2*(n in X)]+=w
    assert total==1
    s=sum(hist)
    return s,hist[3]/s-(hist[1]+hist[3])*(hist[2]+hist[3])/s**2

def pair(n):
    v=F(1,1+n*n);t=F(n,1+n*n)
    return (1-v,v),(t,t)

def main():
    P,T=pair(3); P2,T2=pair(30)
    x=(0,5,3,18);y=(0,-6,-4,F(941,60))
    p,t=P+P2,T+T2
    witness=probe_covariance(p,t,x,y,2)
    c=F(-29744024060306025,18423681927668701715306)
    assert witness["centered"] and not witness["original_cross_square"]
    assert witness["covariance"]==c
    assert enumerate_projection(p,t,x,y,2)==(witness["mass"],c)
    e=probe_covariance(P+(P[0],),T+(T[0],),(1,1,0),(1,-1,0),1)
    assert not e["centered"] and not e["original_cross_square"]
    assert e["covariance"]<0 and endpoint_bad_pair(P+(P[0],))==(0,1)
    rng=Random(623);num=0
    for n in (2,3,4):
        for case in range(12):
            ps,ts=zip(*(pair(rng.randrange(1,11)) for i in range(n)))
            p=tuple(P[rng.randrange(2)] for P in ps);t=tuple(T[0] for T in ts)
            x=tuple(rng.randrange(1,10) for _ in range(n))
            y=[rng.randrange(-9,10) for _ in range(n-1)]
            y.append(-sum(t[i]*x[i]*y[i] for i in range(n-1))/(t[-1]*x[-1]))
            if not any(y):continue
            m=rng.randrange(n+1)
            a=probe_covariance(p,t,x,y,m)
            assert not a["original_cross_square"]
            assert enumerate_projection(p,t,x,y,m)==(a["mass"],a["covariance"])
            num+=1
    centered_end=0
    for n in range(2,10):
        for _ in range(50):
            vs=[rng.randrange(1,501) for j in range(n)]
            p=[F(v,sum(vs)) for v in vs]
            assert endpoint_bad_pair(p) is None
            centered_end+=1
    high=0
    for n in (20,40,80,160,320):
        extra=(F(1,2),)*n
        for D in (10,100,2000):
            P,T=pair(D)
            # a=b=v_D -> 0; C=0 and original cross is zero exactly.
            p=P+P+extra;t=T+T+extra;x=(0,1,0,1)+(0,)*n
            for y in ((0,1,0,-1)+(0,)*n, (1,0,-1,0)+(0,)*n):
                a=probe_covariance(p,t,x,y,2+n//2)
                r=a["covariance"]*a["variance"]/a["leading_numerator"]
                assert a["centered"] and not a["original_cross_square"]
                assert r>0 and abs(r-1)*a["variance"]<2
                high+=1
    # Nonzero offdiagonal slope C also remains in the approximation.
    P,T=pair(3); P2,T2=pair(30)
    for n in (32,64,128,256):
        extra=(F(1,2),)*n
        ax=(0,5,3,18)+(0,)*n;ay=(0,-6,-4,F(941,60))+(0,)*n
        a=probe_covariance(P+P2+extra,T+T2+extra,ax,ay,2+n//2)
        r=a["covariance"]*a["variance"]/a["leading_numerator"]
        assert a["leading_numerator"]>a["slopes"][0]*a["slopes"][1]
        assert r>0 and abs(r-1)*a["variance"]<2
        high+=1
    print("centered rank-four negative",c)
    print("off-center rank-three endpoint negative",e["covariance"])
    print(f"{num+1} independent rational minor checks; {centered_end} centered endpoint certificates; {high} weak/sloped variance checks")

if __name__=="__main__":main()
