"""A200. Exact rank-one mixed slice prefactors and block-ball slice calibration.

quadratic_prefactor(d, normals): original orthogonal base Lebesgue density
prefactor for d-r other slots, before the complementary mixed measure.
For singular ridge measures in ridge coordinates take sqrt(gram_det) times
(d-r)!/d! instead; do not use quadratic_prefactor for that convention.
ball_product_slice(block_dims, free_dims, p): return fractional coefficient
relative to |L| and exponent of h. Only block-split W is covered.
"""
from fractions import Fraction as F
from math import factorial,prod


def det(a):
    n=len(a)
    if any(len(row)!=n for row in a):
        raise ValueError("square matrix required")
    b=[[F(x) for x in row] for row in a]
    ans=F(1)
    for j in range(n):
        k=next((k for k in range(j,n) if b[k][j]),None)
        if k is None:
            return F(0)
        if k!=j:
            b[j],b[k]=b[k],b[j]
            ans=-ans
        pivot=b[j][j]
        ans *= pivot
        for k in range(j+1,n):
            c=b[k][j]/pivot
            for i in range(j+1,n):
                b[k][i]-=c*b[j][i]
    return ans


def gram_det(d,normals):
    if not 0<len(normals)<d or any(len(v)!=d for v in normals):
        raise ValueError("require 1 <= number of normals < d")
    v=[[F(x) for x in a] for a in normals]
    return det([[sum(x*y for x,y in zip(a,b)) for b in v] for a in v])


def quadratic_prefactor(d,normals):
    return F(factorial(d-len(normals)),factorial(d))*gram_det(d,normals)


def ball_product_slice(block_dims,free_dims,p):
    """For L = product of unit Euclidean balls and a block-split W,
    M_W(h) = coefficient * |L| * h**exponent. Both returns exact fractions.
    """
    if not block_dims or len(block_dims)!=len(free_dims):
        raise ValueError("paired block sizes required")
    if any(not isinstance(d,int) or not isinstance(k,int) or d<=0 or not 0<=k<=d
           for d,k in zip(block_dims,free_dims)):
        raise ValueError("invalid block sizes")
    p=F(p)
    m=sum(free_dims)
    if not m or p<=1:
        raise ValueError("positive free dimension and p>1 required")
    return F(prod(factorial(k) for k in free_dims),factorial(m))*p**m, (
        (sum(block_dims)-m+m*(p-1))/p)


if __name__=="__main__":
    e1,e2,e3=(1,0,0),(0,1,0),(0,0,1)
    assert quadratic_prefactor(3,[e2,e3])==F(1,6)
    assert quadratic_prefactor(3,[e1,e1])==0
    assert gram_det(3,[e1,(1,2,0)])==4
    assert ball_product_slice([2,2],[2,0],4)==(16,2)
    assert ball_product_slice([2,2],[1,1],4)==(8,2)
    print("A200: independent/parallel/oblique tests and exact 2:1 product caps pass")
