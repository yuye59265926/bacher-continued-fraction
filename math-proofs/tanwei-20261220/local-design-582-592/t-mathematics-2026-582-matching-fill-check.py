"""Author replay for #582. Put next to matching_fill.py."""
from fractions import Fraction as F
from itertools import combinations,product
from matching_fill import (fractional,pair_fill,cost,tables,evaluate,exhaustive,best_partition)


def validate(ps,r,eps,w):
    m=len(ps)
    E,C,tab=tables(ps,r,eps,w)
    D=1-E
    checked=0
    for bits in product((0,1),repeat=m):
        y={i for i,x in enumerate(bits) if x}
        v=F(0)
        for S,(_,a,b) in tab.items():
            u=y.intersection(S)
            local=a*(1-len(u))+sum(z for (i,j),z in b.items() if i in u and j in u)
            assert local>=0
            if len(u)==1:
                assert local==0
            v+=local
        assert v==evaluate(tab,y)
        h=(len(y)-1)**2+eps
        assert v==D*h+2*E*eps*len(y)
        assert abs(v/h-1)<=E
        checked+=1
    assert C==sum(period for period,_,_ in tab.values())
    return E,C,checked


def main():
    p=(97,101,103,107,109,113)
    z=best_partition(p,3)
    assert z["partitions"]==10 and z["cost"]==2405975
    assert z["weights"]=={(0,3,5):F(1),(1,2,4):F(1)}
    assert z["extra_support_floor"]==3027273 and z["global_by_both_cutoffs"]
    a,b,c=validate(p,3,F(1),z["weights"])
    assert (a,b)==(0,2405975)
    x,y,d=validate(p,3,F(1,4),z["weights"])
    assert (x,y)==(F(3,7),2405975)
    assert len(pair_fill(6,z["weights"]))==9
    print("six-coordinate partition: 10 candidates; exact scalar core",y,
          "threshold HMM",y+1,"below-edge 3/7")
    # A genuinely fractional matching: complement edges are a triangle and a disjoint edge.
    ps=(97,101,103,107,109)
    t=(0,1,2,3,4)
    f={tuple(i for i in t if i not in e):z for e,z in
       [((0,1),F(1,3)),((0,2),F(1,3)),((1,2),F(1,3)),((3,4),F(2,3))]}
    assert len(fractional(5,3,f))==4
    count=c+d
    for ep in (F(2,3),F(1,5)):
        _,_,n=validate(ps,3,ep,f)
        count+=n
    A=exhaustive(ps,3)
    assert A["search_space"]==627
    print("five-coordinate genuinely fractional exact optimum",A["cost"],
          "families",A["search_space"],"cutoff",A["global_by_period_cutoff"])
    cs=validate(ps,3,F(2,3),A["weights"])
    assert cs[1]==A["cost"]
    count+=cs[-1]
    # Uniform family and complete-pair control. No partition is assumed.
    pp=(11,13,17,19,23,29,31)
    all4={S:F(1,20) for S in combinations(range(7),4)}
    for e0 in (F(3,4),F(1,10)):
        _,_,n=validate(pp,4,e0,all4)
        count+=n
    print(count,"exact local positivity, singleton saturation and sum identities")
    # Rational check of the shift obstruction on a deterministic cycle.
    _,_,shifted=tables(p,3,F(1,4),z["weights"])
    S=next(S for S in z["weights"] if 0 in S)
    _,a,b=shifted[S]
    assert a>0 and a*(1-1)==0
    zs=(F(1,2),F(3,4),F(4,5))
    es=tuple(1-v for v in zs)
    raw=[sum(es[i]*es[(i+r+1)%3]*small_prod(zs[(i+j)%3] for j in range(1,r+1))
             for i in range(3)) for r in range(3)]
    # Raise to d to avoid extracting R=(product z_i)^(1/d).
    assert all(raw[2]**3>=small_prod(zs)**(5-r)*raw[r]**3 for r in range(3))
    print("exact shifted singleton and deterministic-cycle return controls")
    try:
        fractional(6,3,{(0,1,2):1})
    except ValueError:
        pass
    else:
        raise AssertionError("non-perfect weights accepted")

def small_prod(xs):
    out=F(1)
    for x in xs:
        out*=x
    return out

if __name__=="__main__":
    main()
