"""Author replay #551; requires rank_two_refresh.py and fixed_factor_minorization.py."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from math import isqrt
from rank_two_refresh import compress,triples,binary_data,binary_feasible,binary_interval,demo
from fixed_factor_minorization import model,family,verify_flow


def slices(M):
    p,E,R=M["pi"],M["emissions"],M["rays"]
    return [[(w*e[a],r) for w,e,r in zip(p,E,R) if e[a]] for a in range(len(E[0]))]


def check_model(C):
    labels,pi,R,P=C["labels"],C["pi"],C["rays"],C["P"]
    E=tuple(tuple(Q(a==b) for b in range(len(R[0]))) for a in labels)
    M=model(pi,E,R)
    n=len(pi)
    assert C["triples"]==M["triples"]
    assert verify_flow(M,tuple(tuple(pi[x]*P[x][y] for y in range(n)) for x in range(n)),C["alpha"])
    @lru_cache(None)
    def v(w):
        if not w:return pi
        z=v(w[:-1])
        return tuple(sum(z[i]*P[i][j] for i,a in enumerate(labels) if a==w[-1])
                     for j in range(n))
    def p(w):
        if not w:return Q(1)
        if len(w)==1:return sum(M["pairs"][w[0]])
        z=M["pairs"][w[0]][w[1]]
        for a,b,c in zip(w,w[1:],w[2:]):
            z*=M["triples"][b][a][c]/M["pairs"][a][b]
        return z
    for k in range(1,6):
        for w in product(range(len(R[0])),repeat=k):
            assert sum(v(w))==p(w)


def above_sqrt(q,N):
    return Q(1+isqrt((q.numerator*N*N)//q.denominator),N)


def rational_near_optimizer(D):
    data=binary_data(D)
    p,mu,Va=data["pairs"],data["means"],data["variances"]
    lo,hi=binary_interval(D,48)
    assert hi-lo==Q(1,2**48) and binary_feasible(data,lo) and not binary_feasible(data,hi)
    alpha=lo-Q(1,2**40)
    N=10**24
    sq0=above_sqrt(alpha*p[0][0],N)
    sq1=above_sqrt(alpha*p[1][1],N)
    dl0=Va[0]/(1-mu[0]-sq0) if Va[0] else Q(0)
    du1=Va[1]/(mu[1]-sq1) if Va[1] else Q(0)
    dev=((dl0,Va[0]/dl0 if dl0 else Q(0)),
         (Va[1]/du1 if du1 else Q(0),du1))
    F=[]
    for a,(l,r) in enumerate(dev):
        mass=sum(p[a])
        if not l+r:
            F.append([(mass,(1-mu[a],mu[a]))])
        else:
            F.append([(mass*r/(l+r),(1-mu[a]+l,mu[a]-l)),
                      (mass*l/(l+r),(1-mu[a]-r,mu[a]+r))])
    C=compress(F)
    assert C["triples"]==D and C["alpha"]>=alpha
    return lo,hi


def three_color_lift():
    M,F,Pstar,alpha=family(Q(1,10))
    emission=((Q(1,3),Q(2,3),Q(0)),)*3+((Q(0),Q(0),Q(1)),)
    R=tuple((r[0]/3,2*r[0]/3,r[1]) for r in M["rays"])
    S=model(M["pi"],emission,R)
    assert verify_flow(S,Pstar,alpha)
    C=compress(slices(S))
    assert C["triples"]==S["triples"] and C["alpha"]>=alpha and len(C["pi"])==5
    check_model(C)
    return float(alpha),float(C["alpha"])


def main():
    for e in (Q(1,6),Q(1,10),Q(1,100),Q(1,1000),Q(1,10000)):
        M,F,Pstar,alpha=family(e)
        C=compress(slices(M))
        assert C["triples"]==M["triples"] and C["alpha"]>=alpha and len(C["pi"])==3
        check_model(C)
        a,b=rational_near_optimizer(C["triples"])
        assert b>=C["alpha"]  # exact upper interval does not exclude the witness
        print("epsilon, fixed optimum, compressed, global (rounded):",e,alpha,C["alpha"],float((a+b)/2))
    S=[]
    for mass,mu,t in ((Q(2,5),Q(3,8),Q(1,10)),(Q(3,5),Q(3,4),Q(1,8))):
        S.append([(mass/2,(1-z,z)) for z in (mu-t,mu+t)])
    T=compress(S)["triples"]
    a,b=rational_near_optimizer(T)
    print("asymmetric 2-variance binary global (rounded):",float((a+b)/2))
    print("random three-color source and compressed floors:",three_color_lift())
    # Exact boundaries: iid floor 1; positive first-order floor 1/2; zero triple floor 0.
    for px,expected in (((Q(1,2),Q(1,2)),Q(1)),((Q(3,4),Q(1,4)),Q(1,2))):
        a,b=px
        D=triples((((Q(1,2),(a,b)),),((Q(1,2),(b,a)),)))
        lo,hi=binary_interval(D,30)
        assert lo==expected and hi-expected<=Q(1,2**30)
    Z=(((Q(1,4),0),(0,Q(1,4))),((Q(1,8),Q(1,8)),(Q(1,8),Q(1,8))))
    assert binary_interval(Z,30)==(0,0)
    # A full affine two-dimensional slice does not get silently compressed.
    P=[[(1,(1,0,0)),(1,(0,1,0)),(1,(0,0,1))] for _ in range(3)]
    try:
        compress(P)
    except ValueError as err:
        assert str(err)=="slice probability factors are not affinely collinear"
    else:
        raise AssertionError("rank-three factors were accepted")
    D0=triples((tuple((Q(1,6),(x,1-x)) for x in (Q(0),Q(1,3),Q(2,3))),
                ((Q(1,2),(Q(2,3),Q(1,3))),)))
    assert binary_interval(D0,48)==tuple(Q(k,2**48) for k in (66427875587675,66427875587676))
    assert binary_interval(demo()["compressed"]["triples"],48)==tuple(Q(k,2**48) for k in (95869107477594,95869107477595))
    assert demo()["global_binary_interval"][0]>Q(1,4)
    print("PASS global brackets, rational near-optimal realizations, 673 words, and boundaries")


if __name__=="__main__":
    main()
