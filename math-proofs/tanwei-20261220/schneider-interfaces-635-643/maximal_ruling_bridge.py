"""A166: maximal silent-defect and ruling certificates (exact rationals).

Input blocks in physical tangent coordinates, and candidate phase rank
upper bound. This verifies algebra, not geometry, actual maximum ranks,
genericity, or the existence of an analytic gluing.
Dependencies: A156 (inertia), A161 (rank and kernel).
"""
from itertools import combinations
from fractions import Fraction as Q
from curved_contact_bridge import inertia
from analytic_seam_contact import rank,kernel


def _sum_rows(mats, ids):
    return [row for i in ids for row in mats[i]]


def _subsets(indices):
    for size in range(len(indices)+1):
        yield from combinations(indices,size)


def maximal_silent_defect(trace, delta):
    """Smallest-cardinality maximum of |K|-b_K; empty allowed for zero."""
    d=len(trace)
    if d<2 or d!=len(delta):
        raise ValueError("slot count")
    n=d-1
    silent=[i for i,t in enumerate(delta) if not t]
    K=()
    deficit=0
    for I in _subsets(silent):
        gap=len(I)-rank(_sum_rows(trace,I),n)
        if gap>deficit:
            K,deficit=I,gap
    return K,deficit


def maximal_ruling_bridge(minus, plus, delta, curvature, phase, group, rank_bound):
    """Audit the sharp rank dichotomy under the theorem's regular-trace premise.

    'union_contact_defect' gives an actual-contact rank upper bound from
    the ruling. 'transverse_forced' gives a lower bound for the dimension
    of phase formal flats, forcing a transverse flat for the silent core.
    The latter contradicts the caller's target-side no-transverse premise.
    """
    d=len(delta)
    n=d-1
    if d<2 or len(minus)!=d or len(plus)!=d or len(curvature)!=n:
        raise ValueError("dimension")
    delta=list(map(Q,delta))
    if any(v<0 for v in delta):
        raise ValueError("negative jump")
    G=[list(map(Q,r)) for r in curvature]
    inertia(G) # verify symmetric
    m=[[list(map(Q,r)) for r in M] for M in minus]
    p=[[list(map(Q,r)) for r in M] for M in plus]
    for i in range(d):
        if any(len(A)!=n or inertia(A)[1] for A in (m[i],p[i])):
            raise ValueError("trace not PSD")
        if any(m[i][j][k]-p[i][j][k]!=delta[i]*G[j][k]
               for j in range(n) for k in range(n)):
            raise ValueError("trace jump incompatible with graph curvature")
    K,deficit=maximal_silent_defect(m,delta)
    if not deficit:
        raise ValueError("no positive silent defect")
    I=tuple(sorted(set(group)))
    if not I or any(i<0 or i>=d for i in I) or not any(delta[i] for i in I):
        raise ValueError("need a group with a jumping slot")
    if phase not in ("minus","plus"):
        raise ValueError("phase")
    a=m if phase=="minus" else p
    bI=rank(_sum_rows(a,I),n)
    if not (bI<=rank_bound<len(I)):
        raise ValueError("not a compatible upper bound on a phase deficit")
    FK=kernel(_sum_rows(a,K),n)
    def pairing(A,v,w):
        return sum(v[j]*A[j][k]*w[k] for j in range(n) for k in range(n))
    cp=inertia([[pairing(G,v,w) for w in FK] for v in FK])
    if (phase=="minus" and cp[1]) or (phase=="plus" and cp[0]):
        raise ValueError("wrong curvature sign on silent core")
    U,R=tuple(sorted(set(I)|set(K))),tuple(sorted(set(I)&set(K)))
    F=kernel(_sum_rows(a,U),n)
    if any(pairing(G,v,e) for v in F for e in kernel([],n)):
        raise ArithmeticError("curvature-kernel identity failed")
    bU=n-len(F)
    data={"core":K,"delta":deficit,"union":U,"overlap":R,"ruling":F}
    if bU+1<len(U):
        return dict(data,kind="union_contact_defect",codim_bound=bU+1)
    if R!=K or bI!=len(I)-1 or rank_bound!=bI:
        raise ArithmeticError("maximal defect uncrossing failed")
    return dict(data,kind="transverse_forced",
                flat_dim_lower_bound=d-rank_bound,tangent_flat_dim=n-bI)


if __name__=="__main__":
    P=lambda a,b:[[a,0],[0,b]]
    g=P(1,-1); Y=P(0,1); X=P(1,0)
    res=maximal_ruling_bridge([Y,Y,X],[Y,Y,Y],[0,0,1],g,"minus",{0,1,2},2)
    assert res["kind"]=="transverse_forced"
    print("A166 minimal example OK")
