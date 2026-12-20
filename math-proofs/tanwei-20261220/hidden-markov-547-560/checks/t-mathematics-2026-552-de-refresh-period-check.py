"""Author replay #552. Requires de_refresh_period.py and rank_two_refresh.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from de_refresh_period import (demo_model,block_data,periodic_witness,
                               de_refresh,shifted_period,trace_disc)
from rank_two_refresh import triples,binary_data,binary_feasible


def word_oracle(P,pi,labels):
    n=len(pi)
    @lru_cache(None)
    def after(w):
        if not w:return pi
        v=after(w[:-1])
        return tuple(sum(v[i]*P[i][j] for i,a in enumerate(labels) if a==w[-1])
                     for j in range(n))
    return lambda w:sum(after(tuple(w)))


def signed(P,pi,t):
    return tuple(tuple(x-t*w for x,w in zip(row,pi)) for row in P)


def triples_from_model(P,pi,labels):
    return triples(tuple(tuple((w,tuple(sum(q for q,c in zip(P[x],labels) if c==j)
                                      for j in range(2)))
                               for x,w in enumerate(pi) if labels[x]==a)
                         for a in range(2)))


def singleton_control():
    pi=(Q(1,5),Q(3,10),Q(1,2))
    labels=(0,0,1)
    rays=((Q(7,8),Q(1,8)),(Q(1,4),Q(3,4)),(Q(1,2),Q(1,2)))
    p=((Q(1,4),Q(1,4)),)*2
    P=tuple(tuple(pi[y]*rays[x][labels[y]]*rays[y][labels[x]]/p[labels[x]][labels[y]]
                  for y in range(3)) for x in range(3))
    a=Q(1,4)
    b=binary_data(triples_from_model(P,pi,labels))
    assert binary_feasible(b,a) and not binary_feasible(b,a+Q(1,1000))
    p=word_oracle(P,pi,labels)
    w=(1,0,0,1)
    assert de_refresh(p,w,a)==0 and de_refresh(p,w,a+Q(1,1000))<0


def nonreversible_clone(P,pi,labels):
    C=((Q(1,3),Q(1,2),Q(1,6)),(Q(1,6),Q(1,3),Q(1,2)),(Q(1,2),Q(1,6),Q(1,3)))
    U=tuple(tuple(P[a][b]*C[i][j] for b,j in product(range(len(P)),range(3)))
            for a,i in product(range(len(P)),range(3)))
    z=tuple(q/3 for q in pi for _ in range(3))
    tag=tuple(a for a in labels for _ in range(3))
    assert any(z[i]*U[i][j]!=z[j]*U[j][i] for i,j in product(range(len(z)),repeat=2))
    p=word_oracle(P,pi,labels)
    q=word_oracle(U,z,tag)
    m=Q(101,1000)
    rv=word_oracle(signed(U,z,m),z,tag)
    n=0
    for k in range(1,6):
        for w in product(range(2),repeat=k):
            assert p(w)==q(w)
            assert (1-m)*de_refresh(p,w,m,False)==rv(w)
            n+=1
    return n


def short_positive(P,pi,labels,t,maxlen):
    R=signed(P,pi,t)
    @lru_cache(None)
    def f(w):
        if not w:
            return (Q(1),)*len(pi)
        v=f(w[1:])
        return tuple(sum(R[x][y]*v[y] for y,a in enumerate(labels) if a==w[0])
                     for x in range(len(pi)))
    count=0
    for n in range(1,maxlen+1):
        for w in product(range(2),repeat=n):
            assert min(f(w))>0
            count+=1
    return count


def main():
    P,pi,labels,a=demo_model()
    data=binary_data(triples_from_model(P,pi,labels))
    assert binary_feasible(data,a) and not binary_feasible(data,a+Q(1,10**6))
    B=block_data(P,pi,labels,a)
    assert B["period0"]==((Q(9,160000),0),(Q(63,80000),Q(9,160000)))
    assert B["discriminant_derivative"]==-Q(81,20000000)
    assert B["discriminant0"]==0
    p=word_oracle(P,pi,labels)
    print("boundary, period and derivative:",a,B["period0"],B["discriminant_derivative"])
    for N,k in ((100,2),(1000,6),(10000,18),(100000,56),(1000000,176),(100000000,1757)):
        t=a+Q(1,N)
        Z=periodic_witness(B,t,k)
        assert Z["k"]==k and Z["unnormalized"]<0 and Z["discriminant"]<0
        assert trace_disc(shifted_period(B,t))==Z["discriminant"]
        if N<=10000:
            assert de_refresh(p,tuple(map(int,Z["word"])),t,False)==Z["unnormalized"]
        print("overshoot and first periodic negative length:",Q(1,N),Z["length"])
    assert short_positive(P,pi,labels,a+Q(1,10000),11)==4094
    assert nonreversible_clone(P,pi,labels)==62
    singleton_control()
    print("PASS 4094 short words positive from every state, 62 irreversible clones, singleton boundary")


if __name__=="__main__":
    main()
