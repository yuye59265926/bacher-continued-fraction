"""#620 author replay, standard library."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, exp, pi, sqrt
from random import Random
from dpp_color_inspect import det,palm_pattern,color_stats,gaussian_parameters


def pmf(K):
    n=len(K)
    M={}
    for p in product((0,1),repeat=n):
        A=[[K[i][j]-F(i==j and p[i]==0) for j in range(n)] for i in range(n)]
        v=(-1)**(n-sum(p))*det(A)
        assert v>=0
        if v:
            M[p]=v
    assert sum(M.values())==1
    return M


def stats(M,C):
    f=[(tuple(sum(x[i] for i in A) for A in C),p) for x,p in M.items()]
    u=tuple(sum(p*t[i] for t,p in f) for i in range(len(C)))
    w=tuple(tuple(sum(p*(t[i]-u[i])*(t[j]-u[j]) for t,p in f)
                  for j in range(len(C))) for i in range(len(C)))
    return u,w


def kernels():
    R=Random(620)
    for j in range(30):
        n=3+j%5
        if j%2:
            ev=[F(R.randrange(1,10),11) for _ in range(n)]
        else:
            ev=[F(i%2) for i in range(n)]
        U=[[F(i==j) for j in range(n)] for i in range(n)]
        for _ in range(3*n):
            i,k=R.sample(range(n),2)
            for row in U:
                a,b=row[i],row[k]
                row[i],row[k]=(3*a-4*b)/5,(4*a+3*b)/5
        A=[[sum(U[i][u]*U[j][u]*ev[u] for u in range(n)) for j in range(n)] for i in range(n)]
        yield A,R


def check_pmfs():
    n=0; thick=0
    for K,R in kernels():
        n0=len(K)
        M=pmf(K)
        C=(tuple(i for i in range(n0) if i%3==0),tuple(i for i in range(n0) if i%3==1))
        orig=stats(M,C)
        assert orig==color_stats(K,C)
        for _ in range(6):
            bits=R.choice(list(M))
            S=R.sample(range(n0),1+R.randrange(0,min(4,n0)))
            pattern=[(i,bits[i]) for i in S]
            z={a:p for a,p in M.items() if all(a[i]==b for i,b in pattern)}
            p=sum(z.values())
            A,q,L=palm_pattern(K,pattern)
            assert p==q and all(entr[1]<=4*(1-entr[0]) for entr in L)
            N={a:v/p for a,v in z.items()}
            assert pmf(A)==N
            B=stats(N,C)
            assert B==color_stats(A,C)
            if det(B[1])>0 and det(orig[1])>0:
                PP,d,t0,t1,ll=gaussian_parameters(K,C,[1,1],pattern)
                assert PP==p and d==det(orig[1])/det(B[1]) and min(t0,t1)>=0
                assert L==ll
                thick+=1
            n+=1
    return n,thick


def hyper_tv(n,r):
    # Exact, avoid repeatedly evaluating the same denominator.
    base=comb(n,n//2)
    s=F(0)
    for j in range(r+1):
        x=n//2-j
        a=comb(r,j)
        b=comb(n-r,x) if 0<=x<=n-r else 0
        s+=abs(F(a*b,base)-F(a,2**r))
    return s/2


def check_limits():
    n0=0
    phi=exp(-.5)/sqrt(2*pi)
    for n in (400,1200,3200,8000):
        r=int(sqrt(n)/2)
        R=F(comb(n-r,n//2-r)*2**r,comb(n,n//2))
        assert abs(float(R)-exp(-r*r/(2*n)))<.025
        tv=float(hyper_tv(n,r))
        assert abs(tv*n/r-phi)<.035,(n,r,tv*n/r)
        mac=float(hyper_tv(n,n//5))
        assert .03<mac<.09
        n0+=1
    return n0


if __name__=='__main__':
    for K,pat in [([[1,0],[0,0]],[(1,1)]),
                  ([[F(1,2),F(1,2)],[F(1,2),F(1,2)]],[(0,1),(1,1)])]:
        try:
            palm_pattern(K,pat)
        except ValueError:
            pass
        else:
            raise AssertionError('impossible event accepted')
    print('exact Palm and Gaussian ledgers',*check_pmfs())
    print('finite sharp-scale controls',check_limits())
