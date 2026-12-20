"""Author replay: complex mixed determinants and projection-affinity constants."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, exp, lgamma
from random import Random
from complex_det_power_cert import (mixed_interval, determinant_norm_square,
    sqrt_interval, sphere_prefactor_square, projection_upper_square,
    haar_expected_affinity_square_interval)

def basis_cross(d):
    e=lambda i:tuple(int(j==i) for j in range(d))
    z=(F(1,2),F(1,2));nz=(-F(1,2),-F(1,2))
    X=((F(1,2),e(0)),(F(1,2),e(1)))
    Y=((F(1,2),(z,z)+(0,)*(d-2)),(F(1,2),(z,nz)+(0,)*(d-2)))
    C=tuple(((1,e(i)),) for i in range(2,d))
    return X,Y,C

def phases(n,real):
    if real:return [[(-1)**((i&j).bit_count()) for j in range(n)] for i in range(n)]
    table=((1,0),(0,1),(-1,0),(0,-1))
    return [[table[((i%4)*(j%4)+2*((i//4)&(j//4)).bit_count())%4] for j in range(n)]
            for i in range(n)]

def main():
    for d in range(2,6):
        X,Y,C=basis_cross(d)
        for a in (1,2,4):
            xx=mixed_interval((X,X)+C,a);yy=mixed_interval((Y,Y)+C,a)
            xy=mixed_interval((X,Y)+C,a)
            assert xx==yy==(F(1,2),)*2
            if a==1:assert xy[0]*xy[0]>F(1,4)
            if a==2:assert xy==(F(1,2),)*2
            if a==4:assert xy==(F(1,4),)*2
    rng=Random(627);mixed=0
    for d in (2,3,4,5):
        for rep in range(8):
            laws=tuple(tuple((F(1,3),tuple((rng.randint(-3,3),rng.randint(-3,3))
                         for j in range(d))) for _ in range(3)) for _ in range(d))
            A,B,*C=laws;C=tuple(C)
            for alpha in (1,2):
                aa=mixed_interval((A,A)+C,alpha)
                bb=mixed_interval((B,B)+C,alpha)
                ab=mixed_interval((A,B)+C,alpha)
                assert ab[0]**2>=aa[1]*bb[1]
                mixed+=1
    aff=0;gm=0
    for real in (False,True):
        b=F(1,2) if real else F(1)
        for n in (4,8,16):
            V=phases(n,real)
            for k in range(1,min(n//2,4)+1):
                I=tuple(combinations(range(n),k))
                vals=[determinant_norm_square([V[i][:k] for i in s])/n**k for s in I]
                assert sum(vals)==1
                lo=sum(sqrt_interval(x,90)[0] for x in vals)
                assert lo**2/len(I)<=projection_upper_square(n,k,real=real)
                aff+=1
        for r in (1,2,3,4,8,16,32,64):
            a,c=sphere_prefactor_square(r,real)
            z=(r*__import__("math").log(r)-lgamma(r+1)
               +2*sum(lgamma(b*j+F(1,2))-lgamma(b*j) for j in range(1,r+1))
               -2*r*(lgamma(b*r+F(1,2))-lgamma(b*r)))
            assert abs(exp(z)-float(a))<1e-10 and a<=c<=1+F(1,10**30)
            gm+=1
        for n,m in ((4,1),(8,3),(16,8),(64,15),(128,64)):
            low,high=haar_expected_affinity_square_interval(n,m,real)
            assert low<=high and low<=projection_upper_square(n,m,real=real)
            gm+=1
    assert haar_expected_affinity_square_interval(2,1)==(F(8,9),)*2
    print(f"{mixed} strict/as-certified mixed AF checks; 4 exponent-four countercontrols")
    print(f"{aff} explicit real/complex frames; {gm+1} spherical/Haar constants checked")

if __name__=="__main__":main()
