"""Author replay #558; requires compact_pair_refresh.py and pair_feature_refresh.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from compact_pair_refresh import compact,active_features
from pair_feature_refresh import prepare,lift,five_cycle_data


def oracle(M,field):
    P,pi,E=M[field],M["pi"],M["labels"]
    lab=tuple(tuple(i for i,b in enumerate(E) if b==a) for a in range(len(set(E))))
    @lru_cache(None)
    def stage(w):
        if len(w)==1:
            return tuple(pi[i] for i in lab[w[0]])
        u=stage(w[:-1])
        return tuple(sum(x*P[i][j] for x,i in zip(u,lab[w[-2]])) for j in lab[w[-1]])
    return lambda v:sum(stage(v)) if v else Q(1)


def rank(A):
    U=[list(map(Q,row)) for row in A]
    d=0
    for j in range(len(U[0])):
        k=next((k for k in range(d,len(U)) if U[k][j]),None)
        if k is None:
            continue
        U[k],U[d]=U[d],U[k]
        for i in range(d+1,len(U)):
            if U[i][j]:
                t=U[i][j]/U[d][j]
                U[i]=[x-t*y for x,y in zip(U[i],U[d])]
        d+=1
        if d==len(U):
            break
    return d


def word_check(A,B,depth):
    m=len(set(A["labels"]))
    count=0
    for field in ("P","residual"):
        p,q=oracle(A,field),oracle(B,field)
        for k in range(1,depth+1):
            for w in product(range(m),repeat=k):
                assert p(w)==q(w)
                count+=1
    return count


def c5():
    D,L,t=five_cycle_data()
    big=lift(D,L,t);small=compact(D,L,t)
    assert len(big["pi"])==50 and len(small["pi"])==25
    P,pi,E=small["P"],small["pi"],small["labels"]
    n=len(pi)
    assert all(E.count(a)==5 for a in range(5))
    assert min(P[i][j]/pi[j] for i,j in product(range(n),repeat=2))==t
    assert any(pi[i]*P[i][j]!=pi[j]*P[j][i] for i,j in product(range(n),repeat=2))
    assert all(rank(A)==5 for A in D)
    p=oracle(small,"P")
    words=tuple(product(range(5),repeat=2))
    H=[[p(u+v) for v in words] for u in words]
    assert rank(H)==25 and rank(P)==25
    return word_check(big,small,4)


def ternary_factor(shrink):
    v=((Q(1,2),Q(1,6),Q(1,3)),(Q(1,6),Q(1,2),Q(1,3)))
    D=(tuple(tuple(sum(r[i]*r[j]/6 for r in v) for j in range(3)) for i in range(3)),)*3
    L=((Q(1,12),Q(1,12),Q(1,3) if shrink else Q(1,6)),)*3
    a=Q(1,16)
    R=compact(D,L,a)
    if shrink:
        assert len(R["pi"])==6
        return word_check(lift(D,L,a),R,4)
    assert len(R["pi"])==9
    S=active_features(prepare(D,L,a))
    G=[];W=[]
    for D0 in S:
        rows=D0["vectors"]
        i=min(range(len(rows)),key=lambda i:rows[i][0])
        j=max(range(len(rows)),key=lambda j:rows[j][0])
        A,B=rows[i],rows[j]
        G.append((A,B))
        w=[(v[0]-A[0])/(B[0]-A[0]) for v in rows]
        W.append(tuple((1-x,x) for x in w))
    r=compact(D,L,a,G,W)
    assert len(r["pi"])==6
    try:
        compact(D,L,a,G,[[(1,0)]*3]*3)
    except ValueError as err:
        assert str(err)=="convex factorization does not recover a shifted row"
    else:
        raise AssertionError("bad nonnegative factorization accepted")
    return word_check(R,r,4)


def controls():
    C=((Q(1,8),Q(1,8)),)*2
    A=compact((C,C),((Q(1,2),)*2,)*2,Q(9,10))
    assert len(A["pi"])==2 and A["P"]==((Q(1,2),)*2,)*2
    S=((0,Q(1,4)),(Q(1,4),0))
    M=compact((S,S),((0,0),(0,0)),0)
    assert len(M["pi"])==4
    return word_check(lift((S,S),((0,0),(0,0)),0),M,4)


if __name__=="__main__":
    counts=(c5(),ternary_factor(False),ternary_factor(True),controls())
    assert counts==(1560,240,240,60)
    print("PASS 50->25 at exact alpha=16/25; H4 rank 25; 9->6 via factor certificate")
    print("PASS exact original and residual word counts:",counts)
