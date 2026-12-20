"""A186. Exact rational matrix weights on true circular slope fibers."""
from fractions import Fraction as Q
from itertools import combinations

def _vec(v):
    return tuple(map(Q,v))

def _dot(u,v):
    return sum(a*b for a,b in zip(u,v))

def disk_matrix_atom(p3,p4,centered_radii=(1,1),trace_weights=(1,1)):
    """Coefficient of pi of 4-slot center mass, two circular normal jumps.

    Trace Hessian in each slot has scalar I part and the common traceless
    linear M(p) from #663. p3, p4 are the two actual exterior slopes.
    """
    p3,p4=_vec(p3),_vec(p4)
    r,s=map(Q,centered_radii)
    a,b=map(Q,trace_weights)
    if len(p3)!=2 or len(p4)!=2 or min(r,s,a,b)<0:
        raise ValueError("bad phase data")
    if _dot(p3,p3)>a*a or _dot(p4,p4)>b*b:
        raise ValueError("exterior trace is not positive semidefinite")
    return r*s*(a*b-_dot(p3,p4))/6

def circle_block_density(unit_p,distances):
    """Conditional product density off centers of four unit disks (#663)."""
    ps=tuple(_vec(p) for p in unit_p)
    rs=_vec(distances)
    if len(ps)!=4 or len(rs)!=4 or min(rs)<=0 or any(len(p)!=2 or _dot(p,p)!=1 for p in ps):
        raise ValueError("require four true two-dimensional unit slopes and positive distances")
    ret=Q(0)
    for i,j in combinations(range(4),2):
        a,b=(t for t in range(4) if t not in (i,j))
        det=ps[i][0]*ps[j][1]-ps[j][0]*ps[i][1]
        ret+=det*det*(1-_dot(ps[a],ps[b]))/(12*rs[i]*rs[j])
    return ret

def rank_one_width_certificate(v,w,sign=1):
    """Algebraic matrix data for the finite rank-one width obstruction.

    Does not infer actual geometric segment directions from sampled matrices;
    the theorem first derives them from additive volume comparison.
    """
    v,w=_vec(v),_vec(w)
    if len(v)!=len(w) or len(v)<2 or sign not in (-1,1):
        raise ValueError("bad dimensions or choice of sign")
    if not any(v[i]*w[j]!=v[j]*w[i] for i,j in combinations(range(len(v)),2)):
        raise ValueError("linearly independent vectors required")
    def B(x):
        return tuple(tuple(a*b for b in x) for a in x)
    return {"v":B(v),"w":B(w),
            "plus":B(tuple(a+b for a,b in zip(v,w))),
            "minus":B(tuple(a-b for a,b in zip(v,w))),
            "half":B(tuple(a+sign*b/2 for a,b in zip(v,w))),
            "sign":sign}

if __name__=="__main__":
    assert disk_matrix_atom((1,0),(0,1))==Q(1,6)
    assert disk_matrix_atom((1,0),(1,0))==0
    assert rank_one_width_certificate((1,0),(0,1))["half"][1][1]==Q(1,4)
    print("A186 exact minimal controls: OK")
