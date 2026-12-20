"""Author replay for #633/A156. Python standard library, no data files."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from random import Random
from curved_contact_bridge import basis, hall_deficits, common_normal_certificate, inertia, saddle_certificate, saddle_axes


def unit(d):
    return tuple(tuple(int(i==j) for j in range(d)) for i in range(d))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def det(M):
    if not M:
        return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in M[1:]]) for j,x in enumerate(M[0]))


def rank_full(rows):
    return det([[dot(x,y) for x in rows] for y in rows])>0


def rainbow(*slots):
    return any(rank_full(rows) for rows in product(*slots))


def verify():
    rng=Random(633)
    bridges=0
    for d in (3,4,5):
        n=(1,)*d
        for _ in range(75):
            G=[tuple(w for w in unit(d) if rng.randrange(4)==0) for j in range(d)]
            p=list(G); q=list(G)
            for i in range(d):
                side=rng.randrange(3)
                if side==0:
                    p[i]=p[i]+(n,)
                elif side==1:
                    q[i]=q[i]+(n,)
            res=common_normal_certificate(p,q,n)
            for phase,key in ((p,"plus_deficits"),(q,"minus_deficits"),
                              ([a+b for a,b in zip(p,q)],"merged_deficits")):
                assert bool(res[key]) != rainbow(*phase)
            bridges += 1

    assert saddle_axes(Q(1,8),1,1)==(Q(1,24),Q(1,256))

    # Exact inertia check via full-rank rational changes of diagonal form.
    forms=0
    for n in range(1,7):
        for _ in range(25):
            P=[[rng.randrange(-2,3) for j in range(n)] for i in range(n)]
            if not det(P):
                P=[list(e) for e in unit(n)]
            D=[rng.randrange(-2,3) for i in range(n)]
            M=[[sum(D[k]*P[k][i]*P[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
            assert inertia(M)==(sum(x>0 for x in D),sum(x<0 for x in D),D.count(0))
            forms += 1
    assert inertia([[0,1],[1,0]])==(1,1,0)
    a,b,c,u=unit(4)
    saddle=[[0,1,0,0],[1,0,0,0],[0,0,0,0],[0,0,0,0]]
    elliptic=[[2,0,0,0],[0,2,0,0],[0,0,0,0],[0,0,0,2]]
    assert saddle_certificate((a,b,c),c,saddle)["propagates"]
    assert not saddle_certificate((a,c,u),c,saddle)["propagates"]
    assert not saddle_certificate((a,b),c,saddle)["transverse"]
    assert not saddle_certificate((a,b,c,u),c,elliptic)["propagates"]

    # Curved seam s=y^2 of C^1 convex f_1,f_2, from the proof:
    # branch gradient spreads only in (y,s) or y. The side Hall witnesses
    # overlap in f_3, and there is no disjoint pair of side witnesses.
    y,s,z,w=unit(4)
    finite=common_normal_certificate(((y,),(y,s),(y,),(z,)),
                                     ((y,s),(y,),(y,),(z,)),s)
    assert tuple(x for x in finite["plus_deficits"] if len(x[0])==2)==(((0,2),1),)
    assert tuple(x for x in finite["minus_deficits"] if len(x[0])==2)==(((1,2),1),)
    assert finite["merged_deficits"]==(((0,1,2),2),((0,1,2,3),3))
    # A generic curved-seam normal = (-2y,1,0,0) gives same certificate.
    windows=0
    for j in range(-8,9):
        t=Q(j,37)
        n=(-2*t,1,0,0)
        assert common_normal_certificate(((y,),(y,s),(y,),(z,)),
            ((y,s),(y,),(y,),(z,)),n)==finite
        for k in range(-8,9):
            height=Q(k,37)
            for order in (2,4):
                p=height-t**order
                first=order*t**(order-1)
                second=order*(order-1)*t**(order-2)
                A=[[second+first**2-p*second,-first],[-first,1]]
                assert det(A)==second*(1-p)>=0
                assert inertia(A)==((2,0,0) if second else (1,0,1))
                low=[[second,0],[0,0]]
                assert inertia(low)==((1,0,1) if second else (0,0,2))
                windows+=1
    # Elliptic one-slot upgrade: Hessian support jump by d, not by one.
    try:
        common_normal_certificate(((),),(unit(4),),c)
    except ValueError:
        pass
    else:
        raise AssertionError("should fail the common-normal hypothesis")
    for t in (Q(1,8),Q(1,16),Q(1,100)):
        Hpos=[[2*t,0,0,0],[0,2*t,0,0],[0,0,1,0],[0,0,0,2*t]]
        Hext=[[(-x if i!=2 else x) for x in row]
              for i,row in enumerate(Hpos)]
        assert inertia(Hpos)==(4,0,0)
        assert inertia(Hext)==(1,3,0)
    return bridges,forms,windows

if __name__=="__main__":
    print("author replay: common-normal Hall, rational inertia, curved-seam Hessians =",verify())
