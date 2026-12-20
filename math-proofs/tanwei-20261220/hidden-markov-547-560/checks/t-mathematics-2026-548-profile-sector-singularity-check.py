"""Author replay #548. Use profile_sector_witness.py and local_support_reversible.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations
from profile_sector_witness import (demo,minor_words,observable,witness,evaluate,
                                    square_filter,pivots,diffuse_witness)
from local_support_reversible import (compile_local, demo as orientation4,
                                     normalize_columns,positive_anchors)


def oracle(M):
    P,E=M["P"],M["emissions"]
    @lru_cache(None)
    def state(w):
        if not w: return M["pi"]
        v=state(w[:-1])
        return tuple(sum(v[i]*E[i][w[-1]]*P[i][j] for i in range(len(v)))
                     for j in range(len(v)))
    return lambda w:sum(state(w))


def canonical(M):
    p,D=M["pairs"],M["triples"]
    def probability(w):
        if not w:return Q(1)
        if len(w)==1:return sum(p[w[0]])
        z=p[w[0]][w[1]]
        for a,b,c in zip(w,w[1:],w[2:]):
            if not z:break
            z*=D[b][a][c]/p[a][b]
        return z
    return probability


def profiles(m, arcs):
    I=tuple(tuple(Q(i==j) for i in range(m)) for j in range(m))
    layers=[]
    for a in range(m):
        S={a}|{b for x,b in arcs if x==a}
        u=tuple(Q(1,2) if j in S else Q(1) for j in range(m))
        layers.append([(1/sum(u),u)]+[(Q(1,2),I[j]) for j in sorted(S)])
    return layers


def projected_test(B,M,weights,center,other):
    f=square_filter(center,other)
    def poly(z):return sum(c*z**i for i,c in enumerate(f))
    prof=tuple(poly(sum(x*y for x,y in zip(weights,e))) for e in M["emissions"])
    mass=sum(q*z for q,z in zip(M["pi"],prof))
    again=sum(M["pi"][x]*M["P"][x][y]*prof[x]*prof[y]
              for x,y in product(range(len(prof)),repeat=2))
    assert evaluate(B,f)==(mass,again)
    return mass,again


def experimental(m, arcs):
    layers=profiles(m,arcs)
    M=compile_local([normalize_columns(x) for x in layers])
    p=canonical(M)
    assert len(M["pi"])==3*m and len(pivots(M["P"]))==3*m
    words=tuple(product(range(m),repeat=2))
    U,V=minor_words(p,words,words)
    assert len(U)==3*m
    weights=tuple(Q(2**i) for i in range(m))
    keys=tuple(sum(w*a for w,a in zip(weights,e)) for e in M["emissions"])
    distinct=set(M["emissions"])
    assert len(set(keys))==len(distinct)
    center=next(k for k,e in zip(keys,M["emissions"]) if max(e)<1)
    other=set(keys)-{center}
    B=observable(p,range(m),U,V,weights)
    z=witness(B,center,other)
    assert z["horizon"]==5 and z["mass"]>0 and z["repeat_mass"]==0
    diffuse=diffuse_witness(B)
    c=diffuse["tv_per_minorization"]
    massdiff=diffuse["mass"]
    assert c>0 and diffuse["repeat_mass"]==0 and massdiff>0
    assert projected_test(B,M,weights,center,other)==(z["mass"],0)
    # Strictly positive, exact alternative is allowed only on the singular boundary.
    dense=compile_local([normalize_columns(positive_anchors(x)) for x in layers],
                        expected=M["triples"])
    assert all(x>0 for row in dense["P"] for x in row)
    assert len(pivots(dense["P"])) < len(dense["pi"])
    # Strictly positive same-size alternatives are approximate only.
    for alpha in (Q(1,16),Q(1,128)):
        Qp=tuple(tuple((1-alpha)*x+alpha*q for x,q in zip(row,M["pi"])) for row in M["P"])
        assert len(pivots(Qp))==3*m
        trial=dict(M,P=Qp)
        trialoracle=oracle(trial)
        C=observable(trialoracle,range(m),U,V,weights)
        mass,again=projected_test(C,trial,weights,center,other)
        assert mass==z["mass"] and again==alpha*mass**2
        ftrial=diffuse_witness(C)
        assert ftrial["mass"]==massdiff and ftrial["repeat_mass"]==alpha*massdiff**2
        assert ftrial["tv_per_minorization"] is None
        tv=sum(abs(p(w)-trialoracle(w)) for w in product(range(m),repeat=5))/2
        assert c*alpha<=tv<=4*alpha
    return (m,len(dense["pi"]),len(pivots(dense["P"])),massdiff,c)


def product_lift_test():
    # Both transitions nonsingular, alias counts differ, profile law is unchanged.
    M=dict(P=((Q(0),Q(1)),(Q(1),Q(0))),
           pi=(Q(1,2),Q(1,2)),emissions=((Q(1),Q(0)),(Q(0),Q(1))))
    B=((Q(3,4),Q(1,4)),(Q(1,4),Q(3,4)))
    L=dict(P=tuple(tuple(M["P"][i][j]*B[a][b] for j,b in product(range(2),repeat=2))
                   for i,a in product(range(2),repeat=2)),
           pi=(Q(1,4),)*4,emissions=tuple(e for e in M["emissions"] for _ in range(2)))
    assert len(pivots(L["P"]))==4
    p,q=oracle(M),oracle(L)
    assert all(p(w)==q(w) for k in range(7) for w in product(range(2),repeat=k))
    # Singular exact refinement can change the emission-profile law.
    iid=dict(P=((Q(1),),),pi=(Q(1),),emissions=((Q(1,2),Q(1,2)),))
    split=dict(P=((Q(1,2),Q(1,2)),)*2,pi=(Q(1,2),)*2,emissions=M["emissions"])
    p,q=oracle(iid),oracle(split)
    assert len(pivots(split["P"]))==1
    assert all(p(w)==q(w)==Q(1,2**k) for k in range(7) for w in product(range(2),repeat=k))


def edge_controls():
    cycle={(0,1),(1,2),(2,3),(3,0)}
    for E,n,dis in ((cycle,12,False),(cycle|{(0,2)},13,True)):
        layers=profiles(4,E)
        M=compile_local([normalize_columns(x) for x in layers])
        tight=compile_local([normalize_columns(positive_anchors(x)) for x in layers],
                            expected=M["triples"])
        assert len(tight["P"])==n and len(pivots(tight["P"]))==12
        assert all(x>0 for row in tight["P"] for x in row)
        p=canonical(M)
        words=tuple(product(range(4),repeat=2))
        U,V=minor_words(p,words,words)
        B=observable(p,range(4),U,V,(1,1,1,1))
        w=diffuse_witness(B)
        assert (w["mass"]>0)==dis and w["repeat_mass"]==0
        assert (w["tv_per_minorization"] is not None)==dis


def main():
    A=demo();assert A["mass"]==Q(1,2) and A["repeat_mass"]==0
    product_lift_test()
    edge_controls()
    m4={(0,1),(1,2),(2,3),(3,0),(0,2),(1,3)}
    m5={(i,(i+k)%5) for i in range(5) for k in (1,2)}
    assert compile_local(orientation4())["grouped_states"]==12
    for m,E in ((4,m4),(5,m5)):
        r=experimental(m,E)
        print("PASS m, strict-positive size/rank, sector mass, TV c:",r)
    print("PASS 2 profile controls, 2 exact edge controls, 2x2 TV experiments, and demo",A["tv_per_minorization"])


if __name__=="__main__":
    main()
