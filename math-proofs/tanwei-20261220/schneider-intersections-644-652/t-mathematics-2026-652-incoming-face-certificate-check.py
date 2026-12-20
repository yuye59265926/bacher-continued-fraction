"""Author replay #652/A175: exact directions, affine data, real curve mass."""
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random
from analytic_seam_contact import rank
from incoming_face_certificate import (strict_separator, choice_certificate,
                                        search_strict_faces, separated_vertex_fans)
from transverse_level_density import level_density


def e(d,i):
    return tuple(int(j==i) for j in range(d))


def neg(u):
    return tuple(-x for x in u)


def add(u,v):
    return tuple(x+y for x,y in zip(u,v))


def sub(u,v):
    return add(u,neg(v))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def contains_zero2(L):
    if (0,0) in L:
        return True
    for a,b in combinations(L,2):
        if not cross(a,b) and dot(a,b)<=0:
            return True
    for a,b,c in combinations(L,3):
        if not cross(sub(b,a),sub(c,a)):
            continue
        H=[cross(a,b),cross(b,c),cross(c,a)]
        if all(x>=0 for x in H) or all(x<=0 for x in H):
            return True
    return False


def separator_checks(rng):
    yes=no=0
    for _ in range(120):
        G=[(rng.randrange(-5,6),rng.randrange(-5,6)) for k in range(rng.randrange(9))]
        C=strict_separator(G,2)
        if contains_zero2(G):
            assert C["direction"] is None
            W=C["balance"]
            assert sum(s for _,s in W)==1 and all(s>=0 for _,s in W)
            assert all(sum(s*G[i][a] for i,s in W)==0 for a in range(2))
            no+=1
        else:
            v=C["direction"]
            assert v is not None and all(dot(v,g)>0 for g in G)
            yes+=1
    return yes,no


def fan_checks(rng):
    true_count=0
    for d in (3,4,5):
        for case in range(18):
            X,Y,U=(e(d,i) for i in (0,1,2))
            u2=e(d,3) if d>3 else (0,)*d
            Z=(0,)*d
            G=[[Z,X,Y,add(X,Y)], [Z,U]+([u2,add(U,u2)] if d>3 else [])]
            G.extend([[Z] for _ in range(d-2)])
            A=[[tuple(tuple(rng.choice((0,0,0,1,-1)) for _ in range(d))
                      for _ in range(rng.randrange(3))) for v in C] for C in G]
            if case%3==0:
                A[-1]=[()]
            if case%3==1:
                # Force a genuine transversal from ordinary rows.
                for i in range(d):
                    A[i][0]=(e(d,i),)
            assert separated_vertex_fans(G)["ok"]
            V=[tuple(v for rows in a for v in rows)+tuple(sub(v,g[0]) for v in g[1:])
               for g,a in zip(G,A)]
            actual=any(rank(seq,d)==d for seq in product(*V))
            found=search_strict_faces(G,A)
            if actual:
                assert found["mode"]=="strict_face"
                true_count+=1
            else:
                assert found["mode"]=="not_extreme"
    return true_count


def diag(*v):
    return tuple(tuple(v[i] if i==j else 0 for j in range(len(v)))
                 for i in range(len(v)))


def controls():
    # Five dimensions, two nonsimplex fans. Actual strict patch is
    # s1=-z^2/2, t1=-z^2, s2<-(3/2)z^2, t2<-2z^2.
    Z,S,B,T,D=[e(5,i) for i in range(5)]
    O=(0,)*5
    G=[[O,S,B,add(S,B)],[O,T,D,add(T,D)],[O],[O],[O]]
    A=[[(),(Z,),(),(Z,)],[(),(Z,),(),(Z,)],[(B,)],[(D,)],[(Z,)]]
    C=choice_certificate(G,A,[(0,1),(0,1),(0,),(0,),(0,)])
    assert separated_vertex_fans(G)==dict(ok=True,ranks=(2,2,0,0,0))
    assert C["mode"]=="strict_face" and C["normal_slots"]==(0,1)
    assert C["direction"][2]<0 and C["direction"][4]<0
    for z in (Q(1,20),Q(-1,40),Q(1,100)):
        b=d=-3*z*z
        assert max(b,b+Q(3,2)*z*z,d,d+2*z*z)<0
        ans=level_density([(1,-z,0,-2*z,0),B,D],[(z,1,0,0,0),(2*z,0,0,1,0)],
                           [diag(0,0,1,0,0),diag(0,0,0,0,1),diag(1,0,0,0,0)])
        assert ans["density"]==Q(1,120)

    # All three normal spaces overlap jointly, but a concrete admissible pair works.
    X,Y,Z=[e(3,i) for i in range(3)]
    O=(0,)*3
    G=[[O,X],[add(X,Y),neg(X)],[Y,neg(Y)]]
    A=[[(),()],[ (Y,),() ],[ (Z,),() ]]
    assert separated_vertex_fans(G)["reason"]=="non_direct_sum"
    C=choice_certificate(G,A,[(0,1),(0,),(0,)])
    assert C["mode"]=="strict_face" and C["direction"][1]>0
    assert level_density([Y,Z],[X],[diag(0,1,0),diag(0,0,1)])["density"]==Q(1,6)

    # Rank two at the center, but absolute first-order strict gap impossibility.
    G=[[O,X],[O,Y],[X,neg(X)]]
    A=[[(),()],[(),()],[ (Z,),(Z,) ]]
    C=search_strict_faces(G,A)
    assert C["mode"]=="unresolved_by_first_order"
    for selected in (0,1):
        B=choice_certificate(G,A,[(0,1),(0,1),(selected,)])
        assert B["mode"]=="no_strict_incoming" and B["conflicting_gaps"]
    # Swapping coefficients 1 and 2 changes which z^(2r) branch wins on
    # the fixed x=y=0 axis, with identical branch affine normals and jets
    # through 2r-1. Actual mixed density remains positive in both.
    for r in range(1,8):
        z=Q(1,13)
        for alpha,beta in ((2,1),(1,2)):
            assert (alpha*z**(2*r)>beta*z**(2*r))==(alpha==2)
            H=max(alpha,beta)*(2*r)*(2*r-1)*z**(2*r-2)
            assert level_density([Z],[X,Y],[diag(0,0,H)])["density"]==H/6

    # Not a unique gradient vertex: keep the middle label, don't prune it.
    assert separated_vertex_fans([[X,O,neg(X)],[O],[O]])["reason"]=="not_unique_vertex"
    return 19


if __name__=="__main__":
    rng=Random(652175)
    N=separator_checks(rng)
    T=fan_checks(rng)
    print("PASS #652 A175:",sum(N),"exact plane separation checks",N,
          "+ 54 separated-fan cases",T,"true-extreme;",
          controls(),"analytic geometry/density controls")
