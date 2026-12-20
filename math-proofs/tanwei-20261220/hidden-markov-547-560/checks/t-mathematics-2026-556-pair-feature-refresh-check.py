"""Author replay #556. Requires pair_feature_refresh.py and de_refresh_period.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pair_feature_refresh import lift,five_cycle_data,five_cycle_word,reversible_gap_constants
from de_refresh_period import de_refresh


def target(D):
    p=tuple(tuple(sum(row) for row in M) for M in D)
    @lru_cache(None)
    def law(w):
        if not w:return Q(1)
        if len(w)==1:return sum(p[w[0]])
        if len(w)==2:return p[w[0]][w[1]]
        a,b,c=w[-3:]
        return law(w[:-1])*D[b][a][c]/p[a][b]
    return law


def from_model(M,field="P"):
    P,pi,E=M[field],M["pi"],M["labels"]
    groups=tuple(tuple(i for i,b in enumerate(E) if a==b) for a in range(len(set(E))))
    @lru_cache(None)
    def state(w):
        J=groups[w[-1]]
        if len(w)==1:
            return tuple(pi[j] for j in J)
        return tuple(sum(q*P[i][j] for i,q in zip(groups[w[-2]],state(w[:-1]))) for j in J)
    return lambda w:sum(state(w)) if w else Q(1)


def cycles():
    D,L,t=five_cycle_data()
    M=lift(D,L,t)
    pi,P=M["pi"],M["P"]
    n=len(pi)
    assert n==50 and min(P[i][j]/pi[j] for i,j in product(range(n),repeat=2))==t
    assert any(pi[i]*P[i][j]!=pi[j]*P[j][i] for i,j in product(range(n),repeat=2))
    p,q,r=target(D),from_model(M),from_model(M,"residual")
    count=checks=0
    for k in range(1,6):
        for w in product(range(5),repeat=k):
            assert p(w)==q(w)
            count+=1
            if k<=4:
                assert r(w)==de_refresh(p,w,t)
                checks+=1
    assert (count,checks)==(3905,780)
    for d,n in ((Q(1,1000),36),(Q(1,10000),113),(Q(1,100000),356)):
        W=five_cycle_word(t+d,n)
        assert W["length"]==n and W["weight"]<0
        assert W["period"]==((Q(4,125)-d/5,-d/125),(Q(1),Q(4,125)))
        assert W["weight"]==de_refresh(p,W["word"],t+d,False)
        print("overshoot, negative five-period length:",d,n)
    C=reversible_gap_constants()
    assert C["unrestricted"]==Q(16,25)
    assert C["reversible_upper"]==Q(2499900001,3906250000)<C["unrestricted"]
    assert Q(4,5)-Q(1,62500)>0
    print("PASS actual irreversible lift, 3905 original words, 780 de-refresh words, and Horn margin")


def nonCP_input_control():
    # Valid reversible observed binary law with indefinite triple slices:
    # alternate each of two interleaved colors. No reversible hidden realization.
    A=((Q(0),Q(1,4)),(Q(1,4),Q(0)))
    D=(A,A)
    assert A[0][0]*A[1][1]-A[0][1]**2<0
    M=lift(D,((0,0),(0,0)),0)
    p,q=target(D),from_model(M)
    assert all(p(w)==q(w) for k in range(1,6) for w in product(range(2),repeat=k))
    assert len(M["pi"])==4
    print("PASS non-CP observable input at t=0")


if __name__=="__main__":
    cycles()
    nonCP_input_control()
