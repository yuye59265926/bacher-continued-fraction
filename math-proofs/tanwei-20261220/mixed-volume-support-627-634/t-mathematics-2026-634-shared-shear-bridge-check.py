"""Author replay #634 / A157. Exact rational; no data files."""
from fractions import Fraction as Q
from itertools import combinations,product
from random import Random
from curved_contact_bridge import basis,inertia
from shared_shear_bridge import (mixed_discriminant,reduced_discriminant,
                                 shear_hessian,shear_hall_certificate,reduced_discriminant_multi)


def unit(n):
    return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))


def diag(vals):
    vals=tuple(vals)
    return [[v if j==i else 0 for j in range(len(vals))] for i,v in enumerate(vals)]


def verify():
    rng=Random(634)
    hess=0
    for n in (2,3,4,5):
        for z in range(12):
            R=[[rng.randrange(-2,3) for j in range(n-1)] for i in range(n-1)]
            G=[[R[i][j]+R[j][i] for j in range(n-1)] for i in range(n-1)]
            grad=[Q(rng.randrange(-3,4),2) for i in range(n-1)]
            T=[]
            for i in range(n):
                P=[[rng.randrange(-2,3) for j in range(n-1)] for i in range(n-1)]
                A=[[sum(P[i][a]*P[j][a] for a in range(n-1))
                    for j in range(n-1)] for i in range(n-1)]
                T.append(shear_hessian(A,G,grad,Q(rng.randrange(-2,3),3),rng.randrange(4)))
            H,B,q=zip(*T)
            assert mixed_discriminant(H)==reduced_discriminant(B,q)
            hess+=1

    multi=0
    for d,normals in ((3,2),(4,2),(5,2),(5,3)):
        m=d-normals
        for _ in range(10):
            B=[diag(rng.randrange(-2,4) for j in range(m)) for i in range(d)]
            qs=[[rng.randrange(0,4) for a in range(normals)] for i in range(d)]
            gs=[[Q(rng.randrange(-2,3),3) for j in range(m)] for a in range(normals)]
            blocks=[]
            for A,q in zip(B,qs):
                block=[[A[i][j]+sum(q[a]*gs[a][i]*gs[a][j] for a in range(normals))
                        for j in range(m)]+[-q[a]*gs[a][i] for a in range(normals)]
                        for i in range(m)]
                block += [[-q[a]*g for g in gs[a]]+
                          [q[a] if a==b else 0 for b in range(normals)] for a in range(normals)]
                blocks.append(block)
            assert mixed_discriminant(blocks)==reduced_discriminant_multi(B,qs)
            multi+=1
    rng=Random(2634)
    ranks=0
    for d in range(2,8):
        E=unit(d-1)
        for j in range(75):
            G=tuple(rng.choice((-1,0,1)) for _ in E)
            flags=tuple(rng.choice(("","+","-","+-")) for _ in range(d))
            base=[tuple(v for a,v in zip(G,E) if rng.randrange(3)==0
                        or (a>0 and "+" in flags[i]) or (a<0 and "-" in flags[i]))
                  for i in range(d)]
            tail=tuple(v for a,v in zip(G,E) if a)
            tight=[basis(A+tail) if flags[i] else A for i,A in enumerate(base)]
            ans=shear_hall_certificate(base,tight,flags)
            if all(ans["side"].values()):
                assert ans["witness"] is not None and dict(ans["merged"])[ans["witness"]]<len(ans["witness"])
            ranks+=1

    # One positive and one negative bending direction. Both phases fail,
    # the base defects are disjoint and each group's true two slots no
    # longer fail. The common shear restores a deficit across four slots.
    a,b,z,w=unit(4)
    base=((b,),(b,),(a,),(a,),(z,))
    tight=((a,b),(a,b),(a,b),(a,b),(z,))
    flags=("+","+","-","-","")
    ans=shear_hall_certificate(base,tight,flags)
    assert ans["route"]=="union" and ans["witness"]==(0,1,2,3)
    assert dict(ans["merged"])[(0,1,2,3)]==3
    controls=0
    for side in (-1,1):
        for j in range(1,18):
            t=Q(side*j,37)
            for y in (Q(-1,8),Q(0),Q(1,8)):
                G=diag((-1,1,0,0))
                grad=(-y,y,0,0)
                S=[(diag((0,2,0,0)),t if t>0 else 0,int(t>0))]*2+[
                    (diag((2,0,0,0)),t if t<0 else 0,int(t<0))]*2+[(diag((0,0,2,0)),0,0)]
                H,B,q=zip(*(shear_hessian(A,G,grad,p,c) for A,p,c in S))
                assert all(inertia(A)[1]==0 for A in H)
                assert reduced_discriminant(B,q)==0
                controls+=1
    # If opposite signs were permitted separate incompatible shears, the
    # same two side shortages do not imply any merged shortage.
    a,b,c=unit(3)
    try:
        shear_hall_certificate(((a,),(a,),(b,),(b,)),
                               ((a,c),(a,c),(b,c),(b,c)),("+","+","-","-"))
    except ValueError as e:
        assert "opposite-sign" in str(e)
    else:
        raise AssertionError("missing essential sign condition")
    # Analytic tangent example whose true rank-one direction varies.
    for y,x in product((Q(-1,4),Q(0),Q(1,4)),(Q(-1,3),Q(1,3))):
        v=(1+y,-x,0)
        G=[[Q(2)/(1+y)**3*a*b for b in v] for a in v]
        assert inertia(G)==(1,0,2)
        H,B,q=zip(*(shear_hessian(A,G,(2*x/(1+y),-x*x/(1+y)**2,0),p,c)
                    for A,p,c in ((G,Q(1,8),1),(G,Q(1,8),1),(G,0,0),(diag((0,0,2)),0,0))))
        assert reduced_discriminant(B,q)==0
        controls+=1
    # If phi' equals the Cantor staircase on t>0 and zero on t<=0,
    # the (0,3^-k) curvature atom-free mass is 2^-k. With a_2=y^2/2
    # the d=2 mixed mass on (0,1) times that interval is 2^(-k-1).
    # Check the dyadic triadic-coordinate recursion without approximating C.
    for k in range(1,13):
        coords=(0,)*k
        A=Q(1,2)
        for digit in coords:
            A=(digit+A)/2
        assert A==Q(1,2**(k+1))  # C(3^-k)/2
    return hess,multi,ranks,controls

if __name__=="__main__":
    print("author replay: exact one/multi-normal blocks, shared sign ranks, curvature/variable fiber =",verify())
