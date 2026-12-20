"""Author replay #565/A88. Matrix tests use stdlib; HMM tests use A87+A83."""
from fractions import Fraction as F
from itertools import product
from random import Random
from functools import lru_cache
from contextlib import redirect_stdout
import io
import json
import sys
from cp_z_perturb import perturb, gram, positive_scaling, _cli
from reflection_refresh import compile_reversible,to_unrestricted


def algebra():
    rng=Random(11565);count=0
    for n in range(1,8):
        for k in range(5):
            terms=[(F(rng.randint(1,5),7),[rng.randrange(1,5) for _ in range(n)])
                   for j in range(1+k)]
            C=gram(terms,n);scale=[F(rng.randint(1,6),3) for i in range(n)]
            M=[[F(0)]*n for i in range(n)]
            for i in range(n):
                for j in range(i):
                    s=C[i][j]*F(rng.randrange(5),4)
                    M[i][j]=M[j][i]=-s
                    M[i][i]+=s*scale[j]/scale[i]
                    M[j][j]+=s*scale[i]/scale[j]
            if k%2: M[-1][-1]+=F(1,3)
            G=[[C[i][j]+M[i][j] for j in range(n)] for i in range(n)]
            a=perturb(terms,M)
            b=perturb(terms,M,scale,False)
            assert gram(a,n)==gram(b,n)==G
            assert len(a)<=n*(n+1)//2
            count+=1
    return count


def boundaries():
    M=[[F(1),-F(1,2),0],[-F(1,2),F(1,4),0],[0,0,F(1,5)]]
    z=positive_scaling(M)
    assert z[1]==2*z[0] and min(z)>0
    C=[(1,[1,1,1])]
    assert gram(perturb(C,M),3)==[[F(1)+v for v in row] for row in M]
    cases=[([[1,-2],[-2,1]],"no positive"),([[1,1],[1,1]],"symmetric Z"),
           ([[2,-2],[-2,2]],"negative entry")]
    for A,reason in cases:
        try:perturb([(1,[1,1])],A)
        except ValueError as e:assert reason in str(e)
        else:raise AssertionError("invalid matrix domain accepted")
    prev=sys.stdin
    try:
        sys.stdin=io.StringIO('{"terms":[[1,[1,1]]],"M":[[1,-1],[-1,1]]}')
        out=io.StringIO()
        with redirect_stdout(out):_cli()
        assert gram(json.loads(out.getvalue())["terms"],2)==[[2,0],[0,2]]
    finally:sys.stdin=prev


def seven():
    m=7;t=F(9,25);mu=F(1,m);d=F(2,35);s=d*d
    Sigma=[[(2*s if i==j else -s if (i-j)%m in (1,m-1) else F(0))
            for j in range(m)] for i in range(m)]
    G=[[Sigma[i][j]+s for j in range(m)] for i in range(m)]
    assert all(sum(G[i][j] for j in range(m) if j!=i)>G[i][i] for i in range(m))
    T=perturb([(1,[d]*m)],Sigma)
    assert gram(T,m)==G
    explicit=[(s,[F(1) if (b-a)%m in (0,4) else F(1,2) if (b-a)%m==2 else F(0)
                  for b in range(m)]) for a in range(m)]
    explicit += [(F(3,4)*s,[int(a==b) for b in range(m)]) for a in range(m)]
    assert gram(explicit,m)==G
    D=[[[mu*(mu*mu+Sigma[i][j]) for j in range(m)]
        for _ in range(m)] for i in range(m)]
    L=[[mu-d]*m for _ in range(m)]
    u=to_unrestricted(D,t,L)
    assert u==[[F(6,175)]*m for _ in range(m)]
    # Negative dependencies along u,u,v,v,u with u=0, v=1.
    assert F(1,1)-F(4,25)-t==2*F(6,25)
    R=compile_reversible(D,t,L,[T]*m)
    P,pi,lab=R["P"],R["pi"],R["labels"];n=len(pi)
    assert all(sum(row)==1 for row in P) and sum(pi)==1
    for i,j in product(range(n),repeat=2):
        assert P[i][j]>=t*pi[j] and pi[i]*P[i][j]==pi[j]*P[j][i]
    group=[[i for i in range(n) if lab[i]==a] for a in range(m)]
    @lru_cache(None)
    def stage(w):
        if len(w)==1:return tuple(pi[i] for i in group[w[0]])
        return tuple(sum(x*P[i][j] for x,i in zip(stage(w[:-1]),group[w[-2]]))
                     for j in group[w[-1]])
    @lru_cache(None)
    def exact(w):
        if len(w)==1:return mu
        if len(w)==2:return mu*mu
        return exact(w[:-1])*D[w[-3]][w[-2]][w[-1]]/(mu*mu)
    count=0
    for k in range(1,5):
        for w in product(range(m),repeat=k):
            assert sum(stage(w))==exact(w);count+=1
    return count,len(T),n


if __name__=="__main__":
    a=algebra();boundaries()
    b,k,n=seven()
    print(f"PASSED #565/A88: {a} exact factorization cases; {b} HMM words; C7 factors/label {k}, {n} hidden states.")
