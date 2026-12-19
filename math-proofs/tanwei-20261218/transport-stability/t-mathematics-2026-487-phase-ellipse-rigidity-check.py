#!/usr/bin/env python3
"""TV #487 replay. Keep phase_ellipse_certificate.py in the in transfer-tools."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random
from phase_ellipse_certificate import certificate,wrap

def addphase(P,Q):
    a,b=P;c,d=Q
    return a*c-b*d,a*d+b*c

def cospair(P,Q): return P[0]*Q[0]+P[1]*Q[1]

def ellipse_identity():
    R=[(F(1),F(0)),(F(-1),F(0)),(F(0),F(1)),(F(0),F(-1)),
       (F(3,5),F(4,5)),(F(5,13),F(-12,13)),(F(-12,13),F(5,13))]
    C=0
    for P,A,B in product(R,repeat=3):
        x=addphase(P,A)[0];y=addphase(P,B)[0]
        a=cospair(A,B); b=addphase(addphase(P,P),addphase(A,B))[0]
        for r in (F(-1),F(-1,3),F(0),F(17,25),F(1)):
            assert x*x+y*y-2*r*x*y-(1-r*r)==(a-r)*(b-r)
            C+=1
    return C

def theta():
    pairs=[(F(3,10),F(1,10)),(F(1,2),F(1,10)),(F(2,5),F(1,5))]
    E=[];sets=[]
    for i,(a,b) in enumerate(pairs,2):
        E.extend([(0,i,a),(i,1,b)])
        sets.append({wrap(a+b),wrap(a-b)})
    assert set.intersection(*sets)==set()
    assert all(sets[i]&sets[j] for i,j in combinations(range(3),2))
    bad=certificate(5,E)
    assert not bad["phase_completion"] and bad["best_tree_angular_error_in_units_pi"]==F(1,5)
    assert bad["sum_ellipse_residual_sq_lower"]>0
    for i,j in combinations(range(3),2):
        # Each actual cycle has its own 4-vertex realization.
        a,b=pairs[i];c,d=pairs[j]
        assert certificate(4,[(0,2,a),(2,1,b),(0,3,c),(3,1,d)])["phase_completion"]
    return bad

def grids():
    rng=Random(487)
    checks=0
    for j in range(65):
        n=4
        E=[(0,1),(1,2),(2,3)]
        E += [(i,k) for i,k in [(0,2),(0,3),(1,3)] if rng.randrange(2)]
        if j%2:
            # Phase data known to come from some assignment.
            p=[F(rng.randrange(8),4) for _ in range(n)]
            Q=[(i,k,wrap(p[i]-p[k])) for i,k in E]
        else:
            Q=[(i,k,F(rng.randrange(5),4)) for i,k in E]
        found=False
        for P in product(range(8),repeat=n-1):
            p=[F(0)]+[F(v,4) for v in P]
            if all(wrap(p[i]-p[k])==a for i,k,a in Q):found=True;break
        out=certificate(n,Q)
        assert out["phase_completion"]==found
        assert (out["sum_ellipse_residual_sq_lower"]==0)==found
        checks+=1
    for e in (F(1,99),F(1,999),F(1,9999)):
        q=[(0,1,F(1,3)),(1,2,F(1,3)),(0,2,F(2,3)+e)]
        out=certificate(3,q,[0,1])
        assert not out["phase_completion"]
        assert out["best_tree_angular_error_in_units_pi"]==e
        assert out["best_tree_cosine_error_lower"]>=e/2
    return checks

def quartic_five_nodes():
    # The 5 directions are represented in one finite chart except infinity.
    # A polynomial of degree <=4 with those roots is zero.
    def matrix_det(M):
        A=[list(map(F,x)) for x in M]
        z=F(1)
        for j in range(len(A)):
            s=next(i for i in range(j,len(A)) if A[i][j])
            if s!=j:A[s],A[j]=A[j],A[s];z=-z
            d=A[j][j];z*=d;A[j]=[x/d for x in A[j]]
            for i in range(j+1,len(A)):
                a=A[i][j];A[i]=[u-a*v for u,v in zip(A[i],A[j])]
        return z
    q=[F(-3,2),F(-1),F(0),F(1,5),F(7,3)]
    assert matrix_det([[x**j for j in range(5)] for x in q])!=0
    # Mixed quartic / radial equality for the arcsine case.
    assert F(3,8)+F(3,8)+2*F(1,8)==(F(1,2)+F(1,2))**2

def run():
    C=ellipse_identity();B=theta();q=grids();quartic_five_nodes()
    print(C,"exact ellipse factorizations;",q,"rational grid completions and 3 near-compatible negative cases.")
    print("Theta: each 4-cycle completes; whole graph doesn't. Exact tree angular discrepancy",
          B["best_tree_angular_error_in_units_pi"],"pi.")
if __name__=="__main__":
    run()
