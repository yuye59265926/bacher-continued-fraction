"""#622 author replay: exact conditional-variance and adaptive TV checks."""
from fractions import Fraction as F
from random import Random
from itertools import product
from dpp_color_inspect import palm_pattern,color_stats
from dpp_bridge_budget import predictable_ledger,fair_tv,two_stage_fair,blind_best


def add(A,B):
    return tuple(tuple(x+y for x,y in zip(a,b)) for a,b in zip(A,B))


def sc(w,A):
    return tuple(tuple(w*x for x in a) for a in A)


def checks():
    R=Random(622)
    out=0; steps=0
    for case in range(31):
        n=3+case%5
        D=[F(R.randrange(1,11),13) for _ in range(n)]
        U=[[F(i==j) for j in range(n)] for i in range(n)]
        for _ in range(3*n):
            i,j=R.sample(range(n),2)
            for row in U:
                a,b=row[i],row[j]
                row[i],row[j]=(3*a-4*b)/5,(4*a+3*b)/5
        K=[[sum(a*b*z for a,b,z in zip(U[i],U[j],D)) for j in range(n)] for i in range(n)]
        C=[tuple(i for i in range(n) if i%3==j) for j in (0,1)]
        old,V0=color_stats(K,C)
        iseq=R.sample(range(n),n)
        S=[(i,R.randrange(2)) for i in iseq]
        rows,_=predictable_ledger(K,C,S)
        Q=tuple(tuple(F(0) for _ in V0) for _ in V0)
        K0=K
        for (i,bit),(u,V,B,N) in zip(S,rows):
            m,S0=color_stats(K0,C)
            p=K0[i][i]
            means=[]; covs=[]; weights=[1-p,p]
            for a in (0,1):
                T,w,_=palm_pattern(K0,[(i,a)])
                m1,S1=color_stats(T,C)
                assert w==weights[a]
                if a==bit:
                    K1=T
                means.append(m1);covs.append(S1)
            assert tuple(sum(w*M[j] for w,M in zip(weights,means)) for j in range(len(C)))==m
            Bstep=tuple(tuple(sum(w*(v[j]-m[j])*(v[k]-m[k]) for w,v in zip(weights,means))
                              for k in range(len(C))) for j in range(len(C)))
            assert add(add(sc(1-p,covs[0]),sc(p,covs[1])),Bstep)==S0
            Q=add(Q,Bstep)
            assert Q==B and u==means[bit] and V==covs[bit]
            assert N==add(add(V,B),sc(-1,V0))
            K0=K1
            steps+=1
        out+=1
    return out,steps


def finite_tv():
    n=0
    for v in (30,64,120,1000):
        k=v//2
        r1=7 if v<100 else 70
        r2=r1+5 if v<100 else 82
        for keep in ([],range(r1+1)):
            m,z=two_stage_fair(v,k,r1,r2,keep)
            assert z==fair_tv(v,k,int(m))
            n+=1
    mean,adaptive=two_stage_fair(1000,500,70,82,[38,39,40])
    best,l,h=blind_best(1000,500,82,mean)
    assert (l,h)==(0,82)
    assert 72<mean<73 and adaptive-best>F(55,100000)
    # Independent direct check of all blind two-point mixtures for this case.
    f=[fair_tv(1000,500,r) for r in range(83)]
    for i in range(83):
        for j in range(i+1,83):
            if i<=mean<=j:
                assert f[i]+(f[j]-f[i])*(mean-i)/(j-i)<=best
    return n,mean,adaptive,best


if __name__=='__main__':
    print('predictable bracket identity checks',*checks())
    n,a,b,c=finite_tv()
    print('extreme policies and finite witness',n,float(a),float(b),float(c),float(b-c))
