"""Author replay for #578; place next to finite_run_gap.py."""
from fractions import Fraction as F
from itertools import product,permutations
from random import Random
from finite_run_gap import (add,mul,sub,inv,pair,power,norm2,certificate,
                            phase_distance,demo_reference,weak_paths,
                            continuation_bound,ceil_log2)


def solve(M,b):
    n=len(M)
    rows=[list(row)+[v] for row,v in zip(M,b)]
    for j in range(n):
        i=next(i for i in range(j,n) if rows[i][j])
        rows[j],rows[i]=rows[i],rows[j]
        p=rows[j][j]
        rows[j]=[v/p for v in rows[j]]
        for i in range(n):
            if i!=j and (p:=rows[i][j]):
                rows[i]=[a-p*b for a,b in zip(rows[i],rows[j])]
    return [row[-1] for row in rows]


def conv(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c


def char(M):
    n=len(M)
    C=[F(0)]*(n+1)
    for p in permutations(range(n)):
        s=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        z=[F(s)]
        for i,j in enumerate(p):
            z=conv(z,[-M[i][j],F(1)]) if i==j else conv(z,[-M[i][j]])
        for i,x in enumerate(z):
            C[i]+=x
    return C


def trace(u,M,v,horizon):
    values=[]
    u=list(u)
    for _ in range(horizon):
        values.append(sum(a*b for a,b in zip(u,v)))
        u=[sum(u[i]*M[i][j] for i in range(len(v))) for j in range(len(v))]
    return values


def dotc(xs):
    v=(F(0),F(0))
    for x in xs:
        v=add(v,x)
    return v


def reference(poles,weights,m):
    f=dotc(mul(a,power(w,m)) for w,a in zip(poles,weights))
    assert f[1]==0
    return f[0]


def checks():
    R,poles,weights,c=demo_reference()
    r=len(poles)
    rng=Random(3842)
    tests=0
    ext=0
    for n in (1,2,3,4):
        d=n+r
        for _ in range(12):
            M=[[F(rng.randrange(7),7*n) for j in range(n)] for i in range(n)]
            u=tuple(F(rng.randrange(9),10*n) for _ in range(n))
            v=tuple(F(rng.randrange(9),10) for _ in range(n))
            y=trace(u,M,v,21)
            x=[reference(poles,weights,m) for m in range(21)]
            eps=max(abs(a-b) for a,b in zip(x[:d],y[:d]))
            C=char(M)
            for j in range(r):
                exact=sum(C[l]*x[j+l] for l in range(n+1))
                side=dotc(mul(a, mul(power(w,j),dotc(mul(pair(c0),power(w,l))
                            for l,c0 in enumerate(C)))) for a,w in zip(weights,poles))
                assert side==pair(exact)
                assert abs(exact)<=2**n*eps
            a=F(3,2)
            W=[[F(i==j)*a-M[i][j] for j in range(n)] for i in range(n)]
            Y=sum(b*t for b,t in zip(u,solve(W,v)))
            X=dotc(mul(b,inv(sub(pair(a),w))) for w,b in zip(poles,weights))
            assert X[1]==0
            h=a-1
            assert abs(Y-X[0])<=2**(2*d)*eps/(h**n*(a-R)**r)
            tests+=1
            for m in range(d,21):
                assert abs(x[m]-y[m])<=continuation_bound(d,m,eps)
                ext+=1
            a,b=weak_paths(u,M,v)
            for i in range(n):
                I=range(n)
                be=max(u[p[0]]*prod0(M[p[h]][p[h+1]] for h in range(len(p)-1))
                       for length in range(1,n+1) for p in permutations(I,length) if p[-1]==i)
                bf=max(v[p[-1]]*prod0(M[p[h]][p[h+1]] for h in range(len(p)-1))
                       for length in range(1,n+1) for p in permutations(I,length) if p[0]==i)
                assert (a[i],b[i])==(be,bf)
                keep=[j for j in I if j!=i]
                Z=trace([u[j] for j in keep],[[M[j][k] for k in keep] for j in keep],
                        [v[j] for j in keep],d)
                for m in range(d):
                    assert 0<=y[m]-Z[m]<=n**(m+1)*min(a[i],b[i])
    print(tests,"exact resolvent and pole-projection comparisons;",ext,"trace extrapolations")
    # An otherwise invisible slower hidden class makes global-radius inference wrong.
    u=[1-F(1,10**24),F(1,10**24)]
    M=[[F(1,64),F(0)],[F(0),F(9,10)]]
    a,b=weak_paths(u,M,[1,1])
    assert a[1]==F(1,10**24) and b[1]==1
    x=trace(u,M,[1,1],20)
    y=trace(u[:1],[[M[0][0]]],[1],20)
    assert all(0<x0-y0<=F(1,10**24) for x0,y0 in zip(x,y))
    print("exact weak-state excision, even with a spurious larger Perron pole")
    assert phase_distance(3,(0,1))>0 and phase_distance(4,(0,1))==0
    for n,bits,w in [(4,717331,73944009),(8,1258139086504,530784017),
                     (12,15351248652686738026,1735776025)]:
        cert=certificate(n,R,poles,weights,c)
        assert cert["short_values"]==n+4 and cert["dyadic_bits"]==bits
        assert cert["relative_values"]==w
    c1=certificate(1,R,poles,weights,c)
    K,J,p,q=c1["K"],c1["J"],c1["powK"],c1["powJ"]
    assert F(1,2**c1["dyadic_bits"])<= K**p*J**q
    print("exact phase controls and compressed short/long budgets")

def prod0(s):
    v=F(1)
    for x in s:
        v*=x
    return v

if __name__=="__main__":
    checks()
