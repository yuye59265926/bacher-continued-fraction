"""Author replay #635/A158: exact rational, no data."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from curved_contact_bridge import basis, hall_deficits, inertia
from shared_shear_bridge import mixed_discriminant
from affine_support_transfer import envelope_direction,perspective_data,normal_hall_subsets,two_block_discriminant


def det2(A):
    return A[0][0]*A[1][1]-A[0][1]*A[1][0]


def verify():
    grid=[Q(j,64) for j in range(-64,65)]
    strict=[(s,s**4,s*s/2) for s in grid]
    gap=0
    for ep in [Q(1,2**k) for k in range(1,11)]:
        ans=envelope_direction(strict,0,ep)
        assert ans["compatible_at_grid_point"] and ans["limiting_loss"]==0
        assert 0 <= ans["loss"] <= ep/16
        assert ans["envelope"]==min(f-ep*g for s,f,g in strict)
        for x in (Q(-1,4),Q(1,4)):
            ans=envelope_direction(strict,x,ep)
            assert ans["limiting_loss"]==x*x/2 and ans["loss"]>=x*x/2
            gap+=1
    bad=envelope_direction([(-1,0,1),(0,0,0),(1,0,1)],0,Q(1,9))
    assert bad["loss"]==bad["limiting_loss"]==1 and not bad["compatible_at_grid_point"]

    # Two different projective denominators; psi(u)=u^4+|u| is strictly
    # convex and nonsmooth. The comparator parabola has the same Jensen
    # equalities after perspective reweighting.
    ctr=(((1,0),),(0,),(0,1),1)
    other=(((1,0),),(0,),(0,1),2)
    vec=[(Q(i,9),Q(j,10)) for i,j in product(range(-2,3),range(-2,3))]
    pts=0
    for a,b in product(vec,vec):
        x=tuple((u+v)/2 for u,v in zip(a,b))
        P=[perspective_data(*ctr,z) for z in (a,b,x)]
        S=perspective_data(*other,x)
        R=[z["ratio"][0] for z in P]
        D=[z["denominator"] for z in P]
        fa,fb,fc=[z*(u**4+abs(u)) for z,u in zip(D,R)]
        qa,qb,qc=[z*u*u/2 for z,u in zip(D,R)]
        assert ((fa+fb)/2==fc)==((qa+qb)/2==qc)==(R[0]==R[1])
        j,k=P[-1]["jacobian"][0],S["jacobian"][0]
        z=det2((j,k))
        assert mixed_discriminant((P[-1]["hessian"],S["hessian"]))==P[-1]["denominator"]*S["denominator"]*z*z/2
        assert (z!=0)==(x[0]!=0)
        pts+=1

    # q=2 genuinely coupled normal blocks (no common congruence diagonalization).
    Q1=((1,0),(0,1));Q2=((1,0),(0,3));Q3=((2,1),(1,2));Q4=((0,0),(0,0))
    N=(Q1,Q2,Q3,Q4)
    assert Q2[0][0]*Q3[0][1]!=Q3[0][1]*Q2[1][1]
    assert normal_hall_subsets(N,2)==((0,1),(0,2),(1,2))
    counts=0
    for u,v,t in product((Q(-1,8),Q(1,8)),(Q(-1,7),0,Q(2,7)),(Q(-1,10),0,Q(1,10))):
        P=[(A[0][0]*t+A[0][1]*t,A[1][0]*t+A[1][1]*t) for A in N]
        B=[((2-Q(1,5)*p-Q(3,5)*u*r,0),(0,0)) for p,r in P[:3]]
        B.append(((0,0),(0,6*max(0,v)**2)))
        full=[]
        for A,Qn in zip(B,N):
            L=((u/5,Q(3,10)*u*u),(0,0))
            C=[[A[i][j]+sum(L[i][k]*Qn[k][l]*L[j][l] for k in range(2) for l in range(2))
                for j in range(2)]+[-sum(L[i][k]*Qn[k][j] for k in range(2)) for j in range(2)]
                for i in range(2)]
            C+=[[-sum(Qn[i][k]*L[j][k] for k in range(2)) for j in range(2)]+list(Qn[i]) for i in range(2)]
            assert inertia(C)[1]==0
            full.append(C)
        actual=two_block_discriminant(B,N)
        assert actual==mixed_discriminant(full)
        assert (actual>0)==(v>0)
        counts+=1

    # Arbitrary PSD blocks, some singular, check all exact block coefficients.
    rng=Random(635)
    blocks=0
    for p,q in ((1,2),(2,2),(2,3),(3,2)):
        for _ in range(10):
            def psd(r):
                a=[[rng.randrange(-2,3) for _ in range(r)] for _ in range(r)]
                return [[sum(u*v for u,v in zip(x,y)) for y in a] for x in a]
            A=[psd(p) for _ in range(p+q)]
            B=[psd(q) for _ in range(p+q)]
            C=[tuple([row+[0]*q for row in a]+[[0]*p+row for row in b]) for a,b in zip(A,B)]
            assert two_block_discriminant(A,B)==mixed_discriminant(C)
            blocks+=1
    return gap,pts,counts,blocks

if __name__=="__main__":
    print("author replay: envelope grid, projective, coupled support, arbitrary blocks =",verify())
