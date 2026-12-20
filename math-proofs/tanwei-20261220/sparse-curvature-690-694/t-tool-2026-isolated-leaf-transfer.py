"""A213: exact adjacent-leaf overlap diagnostics (stdlib Fraction).

The inputs are actual inverse RIGHT slopes on two real leaves, at two
common visible levels. Bounds concern the gauge ambiguity for exact same
data; neither finite samples nor passing a bound prove noise stability.
"""
from fractions import Fraction as F
from math import prod


def transfer_factor(u_lo, u_hi, v_lo, v_hi):
    """Factor bounding positive D_large/D_small in a nonzero ambiguity chain."""
    ul, uh, vl, vh=map(F,(u_lo,u_hi,v_lo,v_hi))
    if not (ul>uh>0 and vl>=vh>0 and vl<=ul and vh<=uh):
        raise ValueError("require a strict inverse-slope drop on the larger-r leaf")
    return max(vl/ul,(vl-vh)/(ul-uh))


def transfer_product(rows):
    """Exact finite-chain product; rows follow transfer_factor's convention."""
    return prod((transfer_factor(*row) for row in rows),start=F(1))


def arc_floor(r, depth=1, floor=F(1,8)):
    """Actual lower accessible height for inverse X(s)=4-1/(s-floor)."""
    r,depth,d=map(F,(r,depth,floor))
    if not (r>0 and depth>0 and 0<=d<=F(1,8)):
        raise ValueError("invalid arc floor parameters")
    return d*r+r*r/(depth+4*r)


def arc_overlap(r,s,depth=1,floor=F(1,8)):
    """Signed width between larger leaf's lower cut and smaller leaf's top."""
    r,s,depth,d=map(F,(r,s,depth,floor))
    if not 0<s<r:
        raise ValueError("require large > small > 0")
    return (d+F(1,4))*s-arc_floor(r,depth,d)


def arc_g(q,r,floor=F(1,8)):
    """Inverse true right slope for a level inside one arc's full tail."""
    q,r,d=map(F,(q,r,floor))
    if not (r>0 and d<q/r<d+F(1,4)):
        raise ValueError("not on this tail")
    return 1/(q/r-d)**2


def arc_pair(r,s,depth=1,floor=F(1,8)):
    """Return two actual common levels and their four inverse right slopes."""
    r,s,dep,d=map(F,(r,s,depth,floor))
    w=arc_overlap(r,s,dep,d)
    if w<=0:
        raise ValueError("no open overlap")
    lo=arc_floor(r,dep,d)+w/3
    hi=arc_floor(r,dep,d)+2*w/3
    return (lo,hi), (arc_g(lo,r,d),arc_g(hi,r,d),arc_g(lo,s,d),arc_g(hi,s,d))


if __name__=="__main__":
    # Consecutive n=4,5 for r_n=1/(3^n+12), a genuinely tiny overlap.
    r,s=F(1,93),F(1,255)
    _,row=arc_pair(r,s)
    print("true overlap",arc_overlap(r,s),"positive ambiguity transfer factor",transfer_factor(*row))
