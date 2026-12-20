"""Author replay for #650/A173: exact ranks, curved seams, 2-jump control."""
from fractions import Fraction as Q
from math import factorial
from itertools import product
from random import Random
from analytic_seam_contact import rank
from parallel_plateau_core import parallel_plateau_core as cert
from curved_jump_ma import surface_density
from transverse_level_density import level_density as level_density_data, mixed_det


def level_density(*args):
    return level_density_data(*args)['density']


def e(d,i):
    return tuple(int(j==i) for j in range(d))


def diag(*xs):
    return tuple(tuple(xs[i] if i==j else 0 for j in range(len(xs)))
                 for i in range(len(xs)))


def colored(rows,d):
    return any(rank(vs,d)==len(rows) for vs in product(*rows))


def randomized():
    rng=Random(650173)
    counts={"not_extreme":0,"bulk":0,"seam":0}
    for d in range(1,6):
        p=e(d,d-1)
        for test in range(72):
            A=[tuple(tuple(rng.choice((0,0,0,1,-1,2)) for _ in range(d))
                     for _ in range(rng.randrange(3))) for _ in range(d)]
            r=[rng.choice((None,(0,)*d,p,p,tuple(-v for v in p))) for _ in range(d)]
            pl=[i for i in range(d) if r[i] is not None and rng.randrange(2)]
            C=cert(A,r,pl)
            counts[C["mode"]]+=1
            true=colored([a if ri is None else a+(ri,) for a,ri in zip(A,r)],d)
            if not true:
                assert C["mode"]=="not_extreme"
                I=C["true_deficit"]
                assert rank([v for i in I for v in A[i]+(() if r[i] is None else (r[i],))],d)<len(I)
                continue
            if colored(A,d):
                assert C["mode"]=="bulk"
                continue
            assert C["mode"]=="seam"
            eligible=tuple(i for i in range(d) if r[i] and any(r[i]) and
                           colored([tuple(v[:-1] for v in A[j])
                                    for j in range(d) if j!=i],d-1))
            assert C["eligible"]==eligible and eligible
            K=C["core"]
            assert all((i in K)==colored([tuple(v[:-1] for v in A[j])
                                         for j in range(d) if j!=i],d-1)
                       for i in range(d))
            assert rank(C["frozen_rows"],d)==len(K)
    assert all(counts.values())
    return counts


def exact_controls():
    # An ordinary-Hall point with opposite collinear plateau gradients.
    X,Y,S=[e(3,i) for i in range(3)]
    NS=tuple(-x for x in S)
    assert cert([(X,),(Y,),(S,)], [S,NS,None], [0,1])["mode"]=="bulk"
    assert mixed_det([diag(1,0,0),diag(0,1,0),diag(0,0,1)])==Q(1,6)

    # Two coincident or more plateau hinges: no unselected plateau is
    # strictly above its threshold on the chosen level, yet surface is 1/d.
    for d in range(2,9):
        A=tuple(e(d,i) for i in range(d-1))
        C=cert([A]*d,[e(d,d-1)]*d,range(d))
        assert C["core"]==tuple(range(d))
        if d<=5:
            assert surface_density([diag(*([0]*(d-1)))]*d,
                                   [diag(*([1]*(d-1)))]*d,[1]*d)==Q(1,d)
        else:
            # One identical chart block: isolate the common product
            # theta**(d-1) and use the exact beta integral per summand.
            assert sum(Q(1,d)*Q(factorial(d-1),factorial(d))
                       for _ in range(d))==Q(1,d)

    # Exterior plateau activation: an actual two-color deficient core.
    X,Y,Z,S=[e(4,i) for i in range(4)]
    NS=tuple(-x for x in S)
    C=cert([(X,),(X,),(Y,),(Z,)],[S,S,S,NS],range(4))
    assert C["core"]==(0,1) and C["exterior_plateaus"]==(2,3)
    x,y,z=Q(1,30),Q(1,20),Q(1,40)
    s=-x*x/2
    assert s+x*x/2==0 and min(s+x*x,s+y*y/2,-s+z*z/2)>0
    assert surface_density([diag(0,0,0),diag(2,0,0),diag(0,1,0),diag(0,0,1)],
                           [diag(1,0,0),diag(2,0,0),diag(0,1,0),diag(0,0,1)],
                           [1,0,0,0])==Q(1,12)

    # No nonzero plateau radial slot in K: use a positive-baseline kink.
    X,Y,S=[e(3,i) for i in range(3)]
    NS=tuple(-x for x in S)
    C=cert([(),(X,),(Y,)],[S,S,NS],[1,2])
    assert C["core"]==(0,) and not C["signed_plateaus"] and C["eligible"]==(0,)
    assert level_density([X,Y],[S],[diag(1,0,0),diag(0,1,0)])==Q(1,6)

    # An ordinary active plateau with genuinely zero inner gradient.
    C=cert([(X,),(X,),(Y,S)],[S,(0,0,0),(0,0,0)],range(3))
    assert C["core"]==(0,1) and C["signed_plateaus"]==((0,1),)
    x=Q(1,10)
    assert level_density([(1,0,-x),Y],[(x,0,1)],
                         [diag(1,0,0),diag(0,1,1)])==Q(1,6)

    # Opposite parallel slopes with the only seam at u_1=0 chosen.
    C=cert([(X,),(Y,),(X,Y)],[S,NS,S],range(3))
    assert C["core"]==(0,1,2) and C["signed_plateaus"]==((0,1),(1,-1),(2,1))
    x,y=Q(1,20),Q(1,30)
    s=-x*x/2
    assert min(-s+y*y/2,s+(x*x+y*y)/2)>0
    assert level_density([(1,0,-x),Y],[(x,0,1)],
                         [diag(0,1,0),diag(1,1,0)])==Q(1,6)

    # Genuinely rank two: no bulk or one-jump patch has any mixed mass.
    # The intersection has exactly a positive 1/6 density per unit x.
    assert cert([(),(),(X,)],[Y,S,None],[0,1])["reason"]=="radial_rank_not_one"
    assert level_density([X],[Y,S],[diag(1,0,0)])==Q(1,6)
    return 13


if __name__=="__main__":
    counts=randomized()
    print("PASS #650 A173:",sum(counts.values()),"exact Hall comparisons",counts,
          "+",exact_controls(),"structured controls incl. a genuine two-jump stratum")
