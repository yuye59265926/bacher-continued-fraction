"""Author replay #559. Requires pair_cone_certificate.py, planar_word_cone.py,
pair_feature_refresh.py and de_refresh_period.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pair_cone_certificate import (compile_cones,from_floors,demo,signed_pairs,
                                   planar_inputs,labels_of_path)
from planar_word_cone import shortest_negative
from pair_feature_refresh import five_cycle_data
from de_refresh_period import de_refresh


def target(D):
    S=signed_pairs(D,0)
    p=S["pairs"]
    @lru_cache(None)
    def q(w):
        if not w:return Q(1)
        if len(w)==1:return sum(p[w[0]])
        if len(w)==2:return p[w[0]][w[1]]
        a,b,c=w[-3:]
        return q(w[:-1])*D[b][a][c]/p[a][b]
    return q


def realized(M,field):
    P,pi,labels=M[field],M["pi"],M["labels"]
    I=tuple(tuple(i for i,b in enumerate(labels) if b==a) for a in sorted(set(labels)))
    @lru_cache(None)
    def f(w):
        if len(w)==1:return tuple(pi[i] for i in I[w[0]])
        u=f(w[:-1])
        return tuple(sum(v*P[i][j] for v,i in zip(u,I[w[-2]])) for j in I[w[-1]])
    return lambda w:sum(f(w)) if w else Q(1)


def compare(D,t,M,depth,residual_depth):
    p,a,b=target(D),realized(M,"P"),realized(M,"residual")
    pi,P=M["pi"],M["P"]
    assert all(P[i][j]>=t*pi[j] for i,j in product(range(len(pi)),repeat=2))
    n=k=0
    for h in range(1,depth+1):
        for w in product(range(len(D)),repeat=h):
            assert p(w)==a(w)
            n+=1
            if h<=residual_depth:
                assert b(w)==de_refresh(p,w,t)
                k+=1
    return n,k


def null_and_boundary():
    D=(((Q(1,8),Q(1,8)),)*2,)*2
    M=demo()
    assert len(M["pi"])==4
    n=compare(D,Q(3,4),M,5,4)
    # First-order law saturated at t=1/2, where residual cross pairs vanish.
    K=((Q(3,4),Q(1,4)),(Q(1,4),Q(3,4)))
    D=tuple(tuple(tuple(K[a][b]*K[b][c]/2 for c in range(2))
                  for a in range(2)) for b in range(2))
    S=signed_pairs(D,Q(1,2))
    R=tuple((h,) for h in S["h"])
    M=compile_cones(D,Q(1,2),R)
    assert len(M["pi"])==2
    b=compare(D,Q(1,2),M,5,4)
    # A false ray-only basis fails to contain the terminal.
    try:
        compile_cones(D,Q(1,2),(((1,0),),)*4)
    except ValueError as e:
        assert str(e)=="vector outside claimed cone span"
    else:
        raise AssertionError("invalid cone certificate accepted")
    return n,b


def asymmetric_control():
    # Genuine order two, stationary but nonreversible observation law.
    A=((0,1,-1),(-1,0,1),(1,-1,0))
    D=(tuple(tuple(Q(1,27)+Q(s,2700) for s in row) for row in A),)*3
    M=from_floors(D,Q(1,4),((Q(1,6),)*3,)*3)
    assert len(M["pi"])==18
    assert target(D)((0,0,1))!=target(D)((1,0,0))
    return compare(D,Q(1,4),M,4,4)


def c5_and_negative():
    D,L,t=five_cycle_data()
    M=from_floors(D,t,L)
    assert len(M["pi"])==50
    checks=compare(D,t,M,4,3)
    t2=t+Q(1,100)
    R=shortest_negative(*planar_inputs(D,t2),65)
    w=labels_of_path(5,R["word"])
    assert len(w)==R["length"]+1 and de_refresh(target(D),w,t2)==R["weight"]<0
    print("five-cycle exact finite-window negative length from signed pair blocks:",len(w))
    return checks


if __name__=="__main__":
    r=(null_and_boundary(),asymmetric_control(),c5_and_negative())
    assert r==(((62,30),(62,30)),(120,120),(780,155))
    print("PASS null quotient, zero-pair deletion, nonsymmetric order-two law, five-cycle cone")
    print("exact original and residual word counts:",r)
