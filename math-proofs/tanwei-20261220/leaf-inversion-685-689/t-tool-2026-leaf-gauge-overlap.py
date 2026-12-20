"""A212: exact witnesses for negative-leaf gauge measurements.
Python stdlib; inputs must be true common levels on eligible leaves (e.g. atoms).
A zero-mass support point is not automatically an observed leaf: justify
approximation of the sampled gauge values by effective leaves if using one.
A nonzero minor rules out a rank-two ambiguity; no minor is inconclusive.
"""
from fractions import Fraction as F
from itertools import combinations


def window_mass(beta_lo, beta_hi, n_lo, n_hi, y_mass=1, z_mass=1):
    blo, bhi, nlo, nhi, ym, zm = map(F, (beta_lo, beta_hi, n_lo, n_hi, y_mass, z_mass))
    if not (0 < blo <= bhi and 0 <= nlo <= nhi and ym >= 0 and zm >= 0):
        raise ValueError("expected true ordered right slopes and cumulatives")
    return (bhi*nhi-blo*nlo)*ym*zm/6


def coincident_jump(beta_left, beta_right, n_left, n_atom, y_mass=1, z_mass=1):
    """Return separately the true slope-jump portion and threshold-atom portion."""
    bl, br, n, atom, ym, zm = map(F, (beta_left, beta_right, n_left, n_atom, y_mass, z_mass))
    if not (0 < bl <= br and min(n, atom, ym, zm) >= 0):
        raise ValueError("invalid one-sided slopes, cumulative or mass")
    return (br-bl)*n*ym*zm/6, br*atom*ym*zm/6


def det3(a):
    (x,y,z),(p,q,r),(l,m,n)=a
    return x*(q*n-r*m)-y*(p*n-r*l)+z*(p*m-q*l)


def rank3_witness(gauge_rows):
    """Given rows by ACTUAL leaf and columns by common physical q, find an exact minor."""
    a=[tuple(map(F,row)) for row in gauge_rows]
    if not a:
        return None
    m=len(a[0])
    if any(len(row)!=m for row in a):
        raise ValueError("nonrectangular samples")
    for rows in combinations(range(len(a)),3):
        for cols in combinations(range(m),3):
            d=det3(tuple(tuple(a[i][j] for j in cols) for i in rows))
            if d:
                return rows, cols, d
    return None


def jump_roof(s, floor=0, jumped=True):
    """Return inverse location, right slope, and true tangent intercept."""
    s,d=F(s),F(floor)
    if not (0<=d<=F(1,8) and d<s<=d+F(1,4)):
        raise ValueError("outside the specified true tail")
    b=d+F(1,8)
    x=4-1/(s-d)-(max(F(0),b-s) if jumped else 0)
    g=1/(s-d)**2+int(jumped and s<b)
    beta=1/g
    return x,beta,s-x*beta


if __name__ == "__main__":
    r=[F(1),F(9,8),F(5,4)]
    q=[F(1,9),F(2,15),F(3,20),F(1,6)]
    matrix=[[1/jump_roof(w/a)[1] for w in q] for a in r]
    rows,cols,d=rank3_witness(matrix)
    print(f"true common-window gauge minor: {rows}, {cols}, determinant={d}")
