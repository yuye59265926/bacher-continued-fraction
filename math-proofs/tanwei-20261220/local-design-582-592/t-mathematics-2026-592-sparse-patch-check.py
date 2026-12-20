"""Author replay for TV #592; put next to sparse_patch.py."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,product
import random

from sparse_patch import (power_scopes,project,tv,patch_bound,missing_pair,
    two_projection_bound,topq,defect,robust_patch,sparse_comparison)


def sharp_star_and_failure():
    mu={(0,0):Q(1)}
    epsilon=Q(1,137)
    nu={(0,0):1-2*epsilon,(1,0):epsilon,(0,1):epsilon}
    J,b=two_projection_bound(mu,nu)
    assert J==(0,1) and b==tv(mu,nu)==2*epsilon
    for m in range(2,9):
        y=[tuple(int(k==i) for k in range(m)) for i in range(m)]
        mu={x:Q(1,m) for x in y}
        assert missing_pair(mu) is None
        for a,b in combinations(range(m),2):
            u=tuple(int(i==a or i==b) for i in range(m))
            nu={x:p for x,p in mu.items() if x not in (y[a],y[b])}
            nu[(0,)*m]=nu[u]=Q(1,m)
            V=tuple(range(m))
            for i in (a,b):
                S=tuple(j for j in V if j!=i)
                assert project(V,mu,S)==project(V,nu,S)
            assert tv(mu,nu)==Q(2,m)
    return 84


def random_star_checks():
    rng=random.Random(592)
    for k in range(100):
        d=3+k%5
        src=list({tuple(rng.randrange(4) for _ in range(d)) for i in range(d-1)})
        mu={x:Q(1,len(src)) for x in src}
        zz=Counter(tuple(rng.randrange(4) for _ in range(d)) for i in range(20))
        nu={x:Q(z,20) for x,z in zz.items()}
        J,b=two_projection_bound(mu,nu)
        assert tv(mu,nu)<=b and J is not None
    # Explicitly use both types of fiber, and make noisy mass leak outside stars.
    P={(0,0,0):Q(1,5),(0,1,0):Q(1,5),(1,0,1):Q(1,5),(2,0,1):Q(1,5),
       (0,1,2):Q(1,5)}
    R={(0,0,0):Q(1,8),(1,1,0):Q(2,8),(1,0,1):Q(2,8),
       (2,1,1):Q(1,8),(0,1,2):Q(2,8)}
    assert tv(P,R)<=two_projection_bound(P,R,(0,1))[1]
    return 101


def noisy_tests():
    rng=random.Random(1592)
    ans=[]
    for q in range(2,7):
        n=q+3
        V=tuple(range(n))
        W={tuple((i//(1+j%3)+j*i)%max(2,q-1) for j in range(n)):Q(1,q-1)
           for i in range(q-1)}
        assert len(W)==q-1 and sum(W.values())==1
        T={S:project(V,W,S) for S in power_scopes(V,q+1)}
        for S,P in T.items():
            if not S:
                continue
            w=next(iter(P))
            u=tuple(9+rng.randrange(2) for _ in S)
            r=Q(1+rng.randrange(4),100_000)
            P[w]-=r
            P[u]=r
        e,_=defect(n,q,T)
        x,queries=robust_patch(n,q,T)
        R=max(tv(T[S],project(V,x,S)) for S in T)
        assert len(x)<=q and R<=patch_bound(q)*e
        assert len(queries)<len(T)
        ans.append((q,len(T),len(queries),e,R))
    return ans


def exponent_lower():
    for q in range(2,8):
        n=q+1; V=tuple(range(n));e=Q(1,10**(q+1))
        T={S:{(0,)*len(S):Q(1)} for S in power_scopes(V,q+1)}
        T[(0,)]={(0,):1-e,(1,):e}
        assert defect(n,q,T)[0]==e
        Y={(0,)*n:1-e/2,(1,)+(0,)*(n-1):e/2}
        assert max(tv(T[S],project(V,Y,S)) for S in T)==e/2


def approximate_cap_check():
    # Truncate approximately sparse local rows, and verify the 2*zeta rule.
    n,q=6,3; V=tuple(range(n)); t=Q(1,10000)
    W={(0,0,0,0,0,0):Q(1,2)-t,(1,0,0,1,0,1):Q(1,3),
       (0,1,0,1,0,1):Q(1,6),(1,1,1,1,1,1):t}
    S={A:project(V,W,A) for A in power_scopes(V,q+1)}
    T={A:topq(r,q) for A,r in S.items()}
    z=max(tv(S[A],T[A]) for A in T)
    e,_=defect(n,q,T)
    X,_=robust_patch(n,q,T)
    assert z<=t and e<=2*z
    assert max(tv(project(V,X,A),S[A]) for A in S)<=z+2*z*patch_bound(q)


def pairwise_sparse_comparison():
    rng=random.Random(5923)
    count=0
    for q in range(2,10):
        for r in range(10):
            n=q+4
            A={tuple(rng.randrange(2) for _ in range(n)) for _ in range(q)}
            B={tuple(rng.randrange(2) for _ in range(n)) for _ in range(q)}
            if r%2:
                B=set(list(B)[:-1])|{min(A)}
            mu={x:Q(1,len(A)) for x in A}
            nu={x:Q(1,len(B)) for x in B}
            S,C=sparse_comparison(mu,nu,q+1)
            assert max(map(len,S))<=q+1 and tv(mu,nu)<=C
            assert len(S)<=1+q//2
            count+=1
    return count


if __name__=="__main__":
    print("sharp two-deletion and star checks:",sharp_star_and_failure(),random_star_checks())
    print("q, number of supplied tables, queries, defect, actual fit:",noisy_tests())
    exponent_lower(); approximate_cap_check()
    print("global sparse comparison checks:",pairwise_sparse_comparison())
    print("L1..L5:",tuple(patch_bound(q) for q in range(1,6)))
    print("author replay passed")
