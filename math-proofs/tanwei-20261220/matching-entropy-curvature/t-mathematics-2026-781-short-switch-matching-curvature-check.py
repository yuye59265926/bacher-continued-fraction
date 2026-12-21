"""A304 author replay: exact frame counts and independent permanent moments."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product, permutations
from math import comb,prod
from pathlib import Path
import random
import runpy

if "frame" not in globals():
    api=runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-short-switch-matching-curvature.py")))
    for k in ("frame","center_probe","variance_bound","short_cycle_ratio"):
        globals()[k]=api[k]


def direct_cycles(W,H):
    n=len(W)
    Q4=F(0);Q6=F(0);Qd=F(0)
    def common(i,j):
        return [k for k in range(n) if W[i][k] and W[j][k]]
    for i,j in combinations(range(n),2):
        for a,b in combinations(common(i,j),2):
            Q4+=(H[i][a]-H[j][a]-H[i][b]+H[j][b])**2
    for i,j,k in combinations(range(n),3):
        for a,b,c in product(common(i,j),common(j,k),common(k,i)):
            val=(H[i][a]-H[j][a]+H[j][b]-H[k][b]+H[k][c]-H[i][c])**2
            if len({a,b,c})==3:
                Q6+=val
            else:
                Qd+=val
    return Q4,Q6,Qd


def weighted_dp(W,H):
    n=len(W)
    W=tuple(tuple(map(F,row)) for row in W)
    ids=(1<<n)-1
    @lru_cache(None)
    def Z(R,C):
        if not R:
            return F(1)
        t=R&-R; i=t.bit_length()-1
        return sum(W[i][j]*Z(R^t,C^(1<<j)) for j in range(n)
                   if C>>j&1 and W[i][j])

    @lru_cache(None)
    def stats(R,C):
        if not R:
            return F(1),F(0),F(0)
        t=R&-R; i=t.bit_length()-1
        ans=[F(0)]*3
        for j in range(n):
            if C>>j&1 and W[i][j]:
                z,a,b=stats(R^t,C^(1<<j))
                v=H[i][j]
                for k,s in enumerate((z,a+v*z,b+2*v*a+v*v*z)):
                    ans[k]+=W[i][j]*s
        return tuple(ans)

    def locks(E):
        R=ids; C=ids; w=F(1)
        for i,j in E:
            R^=1<<i; C^=1<<j; w*=W[i][j]
        return w*Z(R,C)/Z(ids,ids)

    def blocked(q):
        value=F(0)
        for rows in combinations(range(n),q):
            R=ids ^ sum(1<<i for i in rows)
            for cols in combinations(range(n),q):
                C=ids ^ sum(1<<j for j in cols)
                p=Z(R,C)/Z(ids,ids)
                if not p:
                    continue
                z=a=b=F(0)
                for perm in permutations(cols):
                    w=prod(W[i][j] for i,j in zip(rows,perm))
                    v=sum(H[i][j] for i,j in zip(rows,perm))
                    z+=w; a+=w*v; b+=w*v*v
                if z:
                    value+=p*(b-a*a/z)
        return value*F(n//q,comb(n,q))

    z,a,b=stats(ids,ids)
    assert z==Z(ids,ids)
    return b/z-(a/z)**2,locks,blocked


def main():
    rng=random.Random(781)
    ns=0
    for n in (4,5,6,7,8):
        for t in range(12):
            d=(n-1)//2
            W=[[0 if (j-i)%n in set(range(d)) and rng.randrange(3)
                else rng.choice((1,2,3)) for j in range(n)] for i in range(n)]
            X=[[F(rng.randrange(-30,31),7) for j in range(n)] for i in range(n)]
            H=center_probe(W,X)
            f=frame(W,H)
            assert f["norm2"]<=f["frame_upper"]
            assert (f["q4"],f["q6"],f["degenerate"])==direct_cycles(W,H)
            ns+=1
    tests=0
    for n,d in ((6,0),(7,1),(9,2)):
        for q in (0,1):
            W=[[0 if (j-i)%n<d else
                (1 if q==0 else rng.choice([F(1,2),F(3,2),F(1),F(2)]))
                for j in range(n)] for i in range(n)]
            R=short_cycle_ratio(W)
            Wg=[[v*10**i*7**j for j,v in enumerate(row)] for i,row in enumerate(W)]
            assert short_cycle_ratio(Wg)==R
            H=center_probe(W,[[rng.randrange(-7,8) for j in range(n)] for i in range(n)])
            var,lock,blocked=weighted_dp(W,H)
            f=frame(W,H); b=variance_bound(W,H,max(R))
            assert var>=b["uniform"]*f["norm2"] and var>=b["directional"]
            assert var>=blocked(2)>=b["four"]
            assert var>=blocked(3)>=b["six"]
            c=F(b["gap"]-4,2*n)/max(R)
            for k in (1,2,3):
                for _ in range(20):
                    rows=rng.sample(range(n),k);cols=rng.sample(range(n),k)
                    E=tuple(zip(rows,cols))
                    if all(W[i][j] for i,j in E):
                        assert lock(E)>=(c/n)**k
                        if k==1:
                            assert lock(E)<=b["edge_probability_upper"]
                        tests+=1
            if not d and not q:
                assert var==f["norm2"]/(n-1)
    for m in (1,2,3,5):
        n=3*m
        W=[[int(i//m!=j//m) for j in range(n)] for i in range(n)]
        H=[[0 if i//m==j//m else (1 if (j//m-i//m)%3==1 else -1)
            for j in range(n)] for i in range(n)]
        f=frame(W,H)
        assert f["q4"]==0 and f["q6"]==36*m**6 and f["norm2"]==6*m*m
    for m in (2,3,4,5):
        n=2*m
        W=[[int(i//m==j//m or (i,j) in ((0,m),(m,0)))
            for j in range(n)] for i in range(n)]
        A=[[int((i,j) in ((0,m),(m,0))) for j in range(n)] for i in range(n)]
        var,_,_=weighted_dp(W,A)
        p=F(1,m*m+1)
        assert var==4*p*(1-p)
        H=center_probe(W,A)
        assert sum(x*x for row in H for x in row)>=1
    print(f"PASS: {ns} direct frame tests, six exact Gibbs variances and "
          f"pair/triple block expectations, {tests} lock probabilities; "
          "gauge invariance, sharp 2/3 square-frame and 1/2 density controls.")


if __name__=="__main__":
    main()
