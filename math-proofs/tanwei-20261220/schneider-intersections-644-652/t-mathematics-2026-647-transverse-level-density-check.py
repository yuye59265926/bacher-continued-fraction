"""#647 replay: transverse normal/tangent factors and curved Cantor chart."""
from fractions import Fraction as Q
from math import factorial
from random import Random
from transverse_level_density import level_density,det,mixed_det


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def mat_sum(*mats):
    d=len(mats[0])
    return [[sum(A[i][j] for A in mats) for j in range(d)] for i in range(d)]


def normal_frames():
    rng=Random(647)
    checks=0
    for d in range(2,7):
        for m in range(d+1):
            k=d-m
            for rep in range(7):
                E=[[int(i==j) for j in range(d)] for i in range(d)]
                for a in range(2*d):
                    # Exact orthogonal signed coordinate rotation.
                    i,j=rng.sample(range(d),2)
                    E[i],E[j]=E[j],[-z for z in E[i]]
                Qs=[tuple(s*v for v in e)
                    for s,e in zip((rng.randrange(1,6) for _ in range(k)),E[:k])]
                Ns=[tuple(s*v for v in e)
                    for s,e in zip((rng.randrange(1,6) for _ in range(m)),E[k:])]
                A=[]
                for j in range(k):
                    v=[rng.randrange(-3,4) for _ in range(d)]
                    B=[[v[i]*v[l] for l in range(d)] for i in range(d)]
                    if rep%2==0:
                        B=mat_sum(B,[[int(i==l)*(i+1) for l in range(d)] for i in range(d)])
                    A.append(B)
                result=level_density(Qs,Ns,A)
                # Independent direct area-Jacobian polarization at all
                # subsets of ordinary slots, without tangent compression.
                delta=0
                for mask in range(1<<k):
                    H=[[sum(A[b][i][j] for b in range(k) if mask>>b&1)
                        for j in range(d)] for i in range(d)]
                    cols=[tuple(dot(row,v) for row in H) for v in Qs]+Ns
                    delta+=(-1)**(k-mask.bit_count())*abs(det(cols))
                assert result["density"]==delta/factorial(d)
                checks+=1
    print(f"{checks} rational frame Jacobian coefficient comparisons")


def curved():
    for j in range(-20,21):
        z=Q(j,9)
        Qs=[(-z,-2*z,1)]
        Ns=[(1,0,z),(0,1,2*z)]
        A=[[[0,0,0],[0,0,0],[0,0,1]]]
        val=level_density(Qs,Ns,A)
        assert val["chart_det"]==val["tangent_gram_det"]==1+5*z*z
        assert val["density"]==Q(1,6)
    try:
        level_density([(1,0)],[(1,0)],[[[1,0],[0,1]]])
    except ValueError:
        pass
    else:
        raise AssertionError("invalid chart")
    print("41 curved simultaneous-level controls, 1 invalid chart refusal")


if __name__=="__main__":
    normal_frames()
    curved()

