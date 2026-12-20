"""#667 frozen author replay. Standard library plus A190."""
from fractions import Fraction as Q
from itertools import permutations,product
from math import factorial,prod
from random import Random
from pure_curvature_shell import (shared_angle_factor as cf, radial_shell_weight as sw,
       slope_stieltjes_jumps as jumps, parallel_principal_curvatures as pp,
       ellipsoid_axis_curvatures as ec, outer_shell_density as od)

def coefficient(d,value):
    return sum((-1)**(d-sum(b))*value(b) for b in product((0,1),repeat=d))/factorial(d)

rng=Random(667190)
multicolor=0
for m,k in product(range(1,7),range(1,4)):
    for _ in range(8):
        # The first m true phase Jacobians can differ; they must wash out after coloring.
        diagonals=tuple(tuple(Q(rng.randrange(7),rng.randrange(1,5)) for _ in range(k))
                         for __ in range(m+k))
        V=Q(rng.randrange(1,6),rng.randrange(1,6))
        def measure(b):
            alpha=sum(b[:m])
            return V*alpha**m*prod(sum(t*row[j] for t,row in zip(b,diagonals)) for j in range(k))
        perm=sum(prod(diagonals[m+i][perm[i]] for i in range(k)) for perm in permutations(range(k)))
        expected=V*cf(m,k)*perm/factorial(k)
        assert coefficient(m+k,measure)==expected
        multicolor+=1

# Distinct angular functions: true normal box can have a different
# side-length polynomial in every direction. Integrate the actual p
# label for k=1,2 by its exact first/second moments, then polarize.
distinct=0
for m,k in product((2,3),(1,2)):
    for _ in range(9):
        P=tuple(tuple(Q(rng.randrange(5),rng.randrange(1,4)) for j in range(m)) for i in range(m))
        F=tuple(tuple(Q(rng.randrange(4),rng.randrange(1,4)) for j in range(k)) for i in range(m))
        U=tuple(tuple(Q(rng.randrange(5),rng.randrange(1,3)) for j in range(k)) for i in range(k))
        E=tuple(tuple(Q(rng.randrange(4),rng.randrange(1,5)) for j in range(k)) for i in range(m))
        def ordinary(b):
            L=tuple(sum(b[i]*P[i][j] for i in range(m)) for j in range(m))
            A=tuple(sum(b[i]*F[i][j] for i in range(m))+sum(b[m+i]*U[i][j] for i in range(k))
                    for j in range(k))
            means=tuple(L[j]/2 for j in range(m))
            term=A[0]+sum(E[j][0]*means[j] for j in range(m))
            if k==2:
                term=(A[0]*A[1] + sum((E[j][0]*A[1]+E[j][1]*A[0])*means[j] for j in range(m)) +
                      sum(E[i][0]*E[j][1]*L[i]*L[j]/(3 if i==j else 4)
                          for i in range(m) for j in range(m)))
            return prod(L)*term
        def per(M):
            n=len(M)
            return sum(prod(M[i][j] for i,j in enumerate(q)) for q in permutations(range(n)))
        assert coefficient(m+k,ordinary)==cf(m,k)*per(P)/factorial(m)*per(U)/factorial(k)
        distinct+=1
assert cf(3,2)*Q(1,6)*Q(1,2)==Q(1,120)

# Independent computation in rational stereographic local coordinates at an axis:
# x_j'(0)=2*a_j, and derivative of the normalized gradient n_j'(0)=2*a_i/a_j.
# On the parallel shell the displacement derivative is their sum with offset.
axes_cases=0
for n in range(2,7):
    for i in range(n):
        for R in map(Q,("0","1/2","1","7/3")):
            A=tuple(Q(j+1) for j in range(n))
            result=[]
            for j in range(n):
                if j==i:
                    continue
                speed=2*A[j]
                derivative_gradient_j=speed/A[j]**2
                gradient_i=1/A[i]
                gauss_speed=derivative_gradient_j/gradient_i
                result.append(gauss_speed/(speed+R*gauss_speed))
            assert tuple(result)==pp(ec(A,i),R)
            axes_cases+=1

r0,r1=Q(1,4),Q(3,4)
assert pp(ec((1,2,3),0),1)==(Q(1,5),Q(1,10))
assert od(r0,r1,ec((1,2,3),0),1,2)/2==Q(13,96000)
assert od(r0,r1,(1,0),0,2)==0   # Cylinder side loses one true curvature dimension.
assert od(r0,r1,(1,1),0,2)>0
L=jumps(((0,r0),(1,r1)),3)
assert L==((0,Q(1,192)),(1,Q(13,96)))
assert 4*L[0][1]==Q(1,48) # pi coefficient of inner spherical normal area.
assert 2*L[1][1]==Q(13,48) # pi coefficient of either cap on a spherocylinder.
assert 4*sum(b for a,b in L)==Q(9,16) # equals volume of 3/4 ball in slope space.
assert jumps(((0,0),(1,r1)),3)==((1,sw(0,r1,3)),)

print(f"#667: {multicolor} independent exact mixed-color coefficients, "
      f"{distinct} non-shared angular boxes, {axes_cases} parallel Gauss derivative checks, full radial/cylinder controls: OK")
