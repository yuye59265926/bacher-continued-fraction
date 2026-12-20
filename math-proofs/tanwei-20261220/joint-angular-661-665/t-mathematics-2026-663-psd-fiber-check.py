"""#663 independent frozen author replay; A186 plus standard library."""
from fractions import Fraction as Q
from itertools import product,permutations
from math import factorial
from random import Random
from psd_fiber_moments import disk_matrix_atom as atom, circle_block_density as dens, rank_one_width_certificate as cert

def det(A):
    n=len(A)
    out=Q(0)
    for P in permutations(range(n)):
        a=Q(1)
        for j in range(n):
            a*=A[j][P[j]]
        inversions=sum(P[i]>P[j] for i in range(n) for j in range(i+1,n))
        out+=(-1)**inversions*a
    return out

def color(f,n=4):
    return sum((-1)**(n-sum(bits))*f(bits) for bits in product((0,1),repeat=n))/factorial(n)

def angle(t):
    return ((1-t*t)/(1+t*t),2*t/(1+t*t))

def ambient_hessian(p,r,y):
    x,t=y
    J=((x,-t,1,0),(t,x,0,1))
    N=tuple(tuple((int(i==j)-p[i]*p[j])/r for j in range(2)) for i in range(2))
    H=[[sum(J[a][i]*N[a][b]*J[b][j] for a in range(2) for b in range(2))
       for j in range(4)] for i in range(4)]
    H[0][0]+=1+p[0]
    H[0][1]+=p[1]
    H[1][0]+=p[1]
    H[1][1]+=1-p[0]
    return H

def determinant_color(mats):
    return color(lambda s:det([[sum(M[i][j] for z,M in zip(s,mats) if z)
                                for j in range(4)] for i in range(4)]))

def cubature_atom(p3,p4,R,A):
    # Cubature exact up to order two on the disk, independent of the trace formula.
    Rule=((Q(1,2),(0,0)),(Q(1,8),(1,0)),(Q(1,8),(-1,0)),(Q(1,8),(0,1)),(Q(1,8),(0,-1)))
    def ordinary(l):
        r=R[0]*l[0]+R[1]*l[1]
        s=R[0]*l[0]+R[1]*l[1]+A[0]*l[2]+A[1]*l[3]
        center=[l[2]*a+l[3]*b for a,b in zip(p3,p4)]
        out=0
        for beta,(a,b) in Rule:
            px,py=center[0]+r*a,center[1]+r*b
            out+=beta*det(((s+px,py),(py,s-px)))
        return r*r*out
    return color(ordinary)

rng=Random(663186)
for n in range(96):
    P=tuple(angle(Q(rng.randrange(-9,13),rng.randrange(1,12))) for _ in range(4))
    R=tuple(Q(rng.randrange(1,12),rng.randrange(1,8)) for _ in range(4))
    y=Q(rng.randrange(-10,10),7),Q(rng.randrange(-10,10),11)
    actual=determinant_color(tuple(ambient_hessian(P[i],R[i],y) for i in range(4)))
    assert actual==dens(P,R)>=0
    q,r=P[2],P[3]
    p3=tuple(a*R[2] for a in q)
    p4=tuple(b*R[3] for b in r)
    A=R[2]+Q(rng.randrange(2),3),R[3]+Q(rng.randrange(2),5)
    assert cubature_atom(p3,p4,R[:2],A)==atom(p3,p4,R[:2],A)>=0

assert cubature_atom((1,0),(0,1),(Q(1),Q(1)),(1,1))==Q(1,6)
assert cubature_atom((1,0),(1,0),(Q(1),Q(1)),(1,1))==0
assert dens(((1,0),(1,0),(0,1),(0,1)),(1,1,1,1))==Q(1,3)

# Verify the two independent matrix equalities with rational vectors.
widthcases=0
for n in range(2,8):
    for j in range(18):
        v=tuple(Q(rng.randrange(-6,7),rng.randrange(1,6)) for _ in range(n))
        w=tuple(Q(rng.randrange(-6,7),rng.randrange(1,6)) for _ in range(n))
        for sign in (1,-1):
            try:
                M=cert(v,w,sign)
            except ValueError:
                continue
            normal="plus" if sign==1 else "minus"
            for a,b in product(range(n),repeat=2):
                at=lambda lbl:M[lbl][a][b]
                assert at("plus")+at("minus")==2*at("v")+2*at("w")
                assert 4*at("half")+at("w")==2*at(normal)+2*at("v")
            widthcases+=1

print(f"#663: 96 exact 4D smooth determinants, 96 disk cubature atom checks, "
      f"{widthcases} finite width certificates, positive/zero disk controls: OK")
