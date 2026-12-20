"""A199: exact planar harmonic invariant matching; mixed cofactor polarization.

Only the one-harmonic family with 4 | order is certified by harmonic_match.
Volumes and tensors in that function are divided by pi. Uses stdlib only.
For an arbitrary PSD square matrix tuple use mixed_cofactor(), which computes
the polynomial coefficient and does not attempt to certify input PSD.
Run this file for the minimal exact positive/negative examples.
"""
from fractions import Fraction as F
from math import factorial
from itertools import combinations


def harmonic_match(order, delta):
    """Return an exact normalized certificate or reject invalid inputs.

    The body has support (1 + sqrt(eps2)*cos(order*theta))/sqrt(raw_area_pi).
    The two diagonal entries of T2(body)/pi equal tensor_scalar_pi.
    All returned quantities are rational; eps2 is the *square* of amplitude.
    """
    if isinstance(order, bool) or not isinstance(order, int) or order < 4 or order % 4:
        raise ValueError("order must be a positive multiple of 4")
    delta = F(delta)
    if delta < 0:
        raise ValueError("delta must be nonnegative")
    m2 = order**2
    t = 1 + delta/m2
    eps2 = 1-t**-2
    curvature_test = (m2-1)**2*eps2
    if curvature_test >= 1:
        raise ValueError("not strictly positive curvature in this family")
    f = 1 + (1-m2)*eps2/2
    return dict(area_pi=F(1), tensor_scalar_pi=1+delta,
                polar_area_pi=f*t**3, raw_area_pi=f,
                eps2=eps2, curvature_test=curvature_test)


def determinant(matrix):
    """Exact determinant, over rational inputs; determinant of 0x0 is 1."""
    n = len(matrix)
    if any(len(row) != n for row in matrix):
        raise ValueError("expected square matrix")
    a = [[F(x) for x in row] for row in matrix]
    ans = F(1)
    for i in range(n):
        piv = next((j for j in range(i,n) if a[j][i]), None)
        if piv is None:
            return F(0)
        if piv != i:
            a[piv],a[i] = a[i],a[piv]
            ans = -ans
        d = a[i][i]
        ans *= d
        for j in range(i+1,n):
            q = a[j][i]/d
            for k in range(i+1,n):
                a[j][k] -= q*a[i][k]
    return ans


def cofactor(matrix):
    n = len(matrix)
    if any(len(row) != n for row in matrix):
        raise ValueError("expected square matrix")
    return tuple(tuple((-1)**(i+j)*determinant(
        [[matrix[k][l] for l in range(n) if l != j]
         for k in range(n) if k != i])
        for j in range(n)) for i in range(n))


def mixed_cofactor(*slots):
    """Polarized cofactor of d-1 matrices in dimension d >= 2."""
    m = len(slots)
    d = m+1
    if not m or any(len(a)!=d or any(len(row)!=d for row in a) for a in slots):
        raise ValueError("require exactly d-1 matrices of common size d >= 2")
    out = [[F(0) for _ in range(d)] for _ in range(d)]
    for s in range(1,m+1):
        for J in combinations(slots,s):
            C = cofactor([[sum(H[i][j] for H in J) for j in range(d)] for i in range(d)])
            for i in range(d):
                for j in range(d):
                    out[i][j] += (-1)**(m-s)*C[i][j]
    den = factorial(m)
    return tuple(tuple(x/den for x in row) for row in out)


if __name__ == "__main__":
    d = F(1,1000)
    K4,K8 = harmonic_match(4,d),harmonic_match(8,d)
    assert K4["area_pi"] == K8["area_pi"] == 1
    assert K4["tensor_scalar_pi"] == K8["tensor_scalar_pi"] == F(1001,1000)
    assert K4["polar_area_pi"]-K8["polar_area_pi"] == F(98275775229,524288000000000)
    try:
        harmonic_match(8,1)
    except ValueError:
        pass
    else:
        raise AssertionError("false positive curvature")
    A = ((0,0,0),(0,1,0),(0,0,0))
    B = ((0,0,0),(0,0,0),(0,0,1))
    assert mixed_cofactor(A,B)[0][0] == F(1,2)
    assert not any(map(any,mixed_cofactor(A,A)))
    print("A199: exact harmonic pair and distinct/parallel tests passed")
