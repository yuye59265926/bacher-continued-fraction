"""Author replay (#603). Requires quantile_tomography.py plus A125."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
from collections import defaultdict

from quantile_tomography import (
    dot,pack,quantile_zip,integrate_unit_cells,recover,checksum_row,
    checksum_deficit,quantile_validation_bound,checksum_transport_components,
)
from random_pilot_tomography import invert_contrasts,norm_inf


def project(A,u):
    return pack((dot(a,u),w) for a,w in A)


def query(A):
    return lambda u:project(A,u)


def margin(A,a,q,M):
    return all(abs(dot(a,v))>norm_inf(v)/F(2*M*len(a))
               for ((x,_),(y,_)) in combinations(A,2)
               for v in [tuple(xi-yi for xi,yi in zip(x,y))])


def same_u_errors(model,res):
    index={dot(res.rows[0],x):x for x,w in model}
    anchor=project(model,res.rows[0])
    for w,tup in quantile_zip((anchor,)+res.reports):
        truth=index[tup[0]]
        guess=invert_contrasts(res.contrast_plan,tup[1],tup[2:])
        yield w,norm_inf(tuple(x-y for x,y in zip(truth,guess)))


def noisy_one(A,a,eps,rng,R=None):
    table=[]
    for y,w in project(A,a):
        for f in [F(1,3),F(2,3)]:
            z=y+eps*F(rng.randrange(-9,10),9)
            if R is not None:
                z=min(R,max(-R,z))
            table.append((z,w*f))
    return pack(table)


def observed_coupling_cost(A,tables):
    truth={x[0]:x for x,_ in A}
    return sum(w*norm_inf(tuple(x-y for x,y in zip(truth[z[0]],z[1:])))
               for w,z in quantile_zip((project(A,(1,)+(0,)*(len(tables)-1)),)+tuple(tables)))


def sum_rank_cost(A,tables,w):
    indexed=sorted(A,key=lambda item: (dot(w,item[0]),item[0]))
    indices=[(F(i),m) for i,(_,m) in enumerate(indexed)]
    costs=[(mass,tuple(x-y for x,y in zip(indexed[int(z[0])][0],z[1:])))
           for mass,z in quantile_zip((indices,)+tuple(tables))]
    return (sum(m*sum((a*x)**2 for a,x in zip(w,v)) for m,v in costs),
            sum(m*norm_inf(v)**2 for m,v in costs))


def main():
    rng=Random(6032026)
    exact=noisy=equal=blocks=0
    for d in range(2,13):
        for q in range(2,7):
            M=2*q*(q-1)
            for sample in range(4):
                sz=q if sample else max(1,q-1)
                W=[rng.randrange(1,100) for _ in range(sz)]
                if sample==1:
                    W[0]=1
                    W[-1]=500000
                X=[tuple(F(rng.randrange(-12,13),7) for k in range(d))
                   for _ in range(sz)]
                if len(set(X))<len(X):
                    X=[tuple([x[0]+F(i,10000)])+x[1:] for i,x in enumerate(X)]
                if sample==2:
                    X[1]=tuple(x+F(1,1000000) for x in X[0])
                A=pack((x,F(w,sum(W))) for x,w in zip(X,W))
                e=F(1,111)
                seed=rng.randrange(10**9)
                r=recover(d,q,query(A),M=M,seed=seed,pivot=sample%d)
                assert len(r.rows)==d and all(sum(map(abs,a))<=1 for a in r.rows)
                if margin(A,r.rows[0],q,M):
                    assert r.atoms==A
                    exact+=1
                    n=recover(d,q,lambda a:noisy_one(A,a,e,rng),M=M,seed=seed,pivot=sample%d)
                    b=r.contrast_plan.beta
                    ends=list(same_u_errors(A,n))
                    assert max(v for w,v in ends)<=(3*b+5)*e
                    assert sum(w*v for w,v in ends)<=(2*b+3+(b+2)*(d-1))*e
                    noisy+=1
                    blocks+=len(n.atoms)>q
                    U=pack((x,F(1,sz)) for x in X)
                    eq=recover(d,sz,lambda a:noisy_one(U,a,e,rng),M=M,seed=seed,
                               pivot=sample%d,equal_weights=True)
                    z=integrate_unit_cells(quantile_zip(eq.reports),sz)
                    targets=sorted(U,key=lambda s:dot(eq.rows[0],s[0]))
                    ds=[norm_inf(tuple(x-y for x,y in zip(t[0],
                                      invert_contrasts(eq.contrast_plan,y[0],y[1:]))))
                        for t,y in zip(targets,z)]
                    assert len(eq.atoms)<=sz
                    assert sum(ds)/sz<=(2*b+3+(b+2)*min(d-1,sz))*e
                    equal+=1
    exact_checks=noisy_checks=0
    for d in range(2,9):
        axes=tuple(tuple(F(int(i==j)) for i in range(d)) for j in range(d))
        w=(F(1,2),)+(F(1,2*(d-1)),)*(d-1)
        coeff=checksum_row(axes,w)
        for _ in range(17):
            A=pack(((F(i),)+tuple(F(rng.randrange(-6,9),3) for _ in range(d-1)),F(1,4))
                   for i in range(4))
            tabs=tuple(project(A,a) for a in axes)
            D=checksum_deficit(tabs,w,project(A,coeff))
            cost=observed_coupling_cost(A,tabs)
            assert 0<=cost<=quantile_validation_bound(D,1,1,w)
            wd,ground=sum_rank_cost(A,tabs,w)
            assert 0<=wd<=2*D
            a,b=checksum_transport_components(D,1,w)
            assert a==0 and ground<=b
            exact_checks+=1
            eps=F(1,10)
            R=F(4)
            ntabs=tuple(noisy_one(A,a,eps,rng,R) for a in axes)
            check=noisy_one(A,coeff,eps,rng,R)
            delta=checksum_deficit(ntabs,w,check)
            assert abs(delta-D)<=4*R*eps
            cost=observed_coupling_cost(A,ntabs)
            assert 0<=cost<=quantile_validation_bound(delta,1,1,w,noise=eps,radius=R)
            _,ground=sum_rank_cost(A,ntabs,w)
            a,b=checksum_transport_components(delta,1,w,noise=eps,radius=R)
            assert ground<=a+b or (ground-a-b)**2<=4*a*b
            noisy_checks+=1
    sharp=obstructions=0
    for k in range(1,17):
        t=F(1,2**k)
        W=(F(1,3),F(2,3))
        T=[[(0,F(1,2)),(t,F(1,2))]]*2
        D=checksum_deficit(T,W,[(t/3,F(1,2)),(2*t/3,F(1,2))])
        assert D==W[0]*W[1]*t*t
        assert quantile_validation_bound(D,1,t,W)==t
        sharp+=1
        W=(F(1,3),)*3
        B=pack([((0,0,t),F(1,3)),((0,t,0),F(1,3)),((1,2*t,2*t),F(1,3))])
        I=[(1,0,0),(0,1,0),(0,0,1)]
        T=[project(B,a) for a in I]
        D=checksum_deficit(T,W,project(B,W))
        assert D==2*t*t/27
        wd,ground=sum_rank_cost(B,T,W)
        assert wd<=2*D and ground<=checksum_transport_components(D,1,W)[1]
        assert quantile_validation_bound(D,1,1,W)==2*t*t/3 < 2*t/3
        obstructions+=1
    print(f"{exact} weighted exact, {noisy} noisy W1/W_inf ({blocks} above cap), "
          f"{equal} known equal cells, {exact_checks}+{noisy_checks} checksums, "
          f"{sharp} sharp, {obstructions} noninjective-anchor obstructions")


if __name__=="__main__":
    main()
