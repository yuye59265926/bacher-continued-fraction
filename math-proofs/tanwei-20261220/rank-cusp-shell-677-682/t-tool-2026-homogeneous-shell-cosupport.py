"""A204: weighted Hall first release, and exact simplex-shell calibration.

Inputs are rational spanning row lists for ordinary slope-difference spaces
and rooted homogeneous slope bodies. The former are used when un-released.
The enumeration is exponential and intended for small exact certificates.
Simplex formulas use the level coordinate t of the point (t,...,t), not
its Euclidean radius sqrt(d)*t.
"""
from fractions import Fraction as F
from itertools import combinations
from math import factorial


def _rank(rows,d):
    a=[[F(x) for x in row] for row in rows]
    if any(len(row)!=d for row in a):
        raise ValueError("direction vector has wrong dimension")
    r=0
    for j in range(d):
        p=next((p for p in range(r,len(a)) if a[p][j]),None)
        if p is None:
            continue
        a[r],a[p]=a[p],a[r]
        t=a[r][j]
        a[r]=[x/t for x in a[r]]
        for i in range(r+1,len(a)):
            if a[i][j]:
                t=a[i][j]
                a[i]=[x-t*y for x,y in zip(a[i],a[r])]
        r+=1
    return r


def weighted_release_profile(ordinary,roots,degrees,enabled=None):
    """Return {exponent: tuple of positive release masks}. Empty mask = atom."""
    d=len(ordinary)
    if not d or len(roots)!=d or len(degrees)!=d:
        raise ValueError("paired bases and degrees needed")
    if any(len(row)!=d for pool in [*ordinary,*roots] for row in pool):
        raise ValueError("direction vector has wrong dimension")
    degrees=tuple(map(F,degrees))
    if any(p<=1 for p in degrees):
        raise ValueError("all ordinary releases must have degree >1")
    if enabled is None:
        enabled=tuple(range(d))
    else:
        enabled=tuple(sorted(set(enabled)))
        if any(i not in range(d) for i in enabled):
            raise ValueError("invalid enabled slot")
    indices=[I for k in range(1,d+1) for I in combinations(range(d),k)]
    ans={}
    for k in range(len(enabled)+1):
        for S in combinations(enabled,k):
            spaces=[roots[i] if i in S else ordinary[i] for i in range(d)]
            if all(_rank([v for i in I for v in spaces[i]],d)>=len(I) for I in indices):
                e=sum((degrees[i]-1 for i in S),F(0))
                ans.setdefault(e,[]).append(S)
    return {e:tuple(ans[e]) for e in sorted(ans)}


def simplex_shell_atom(thresholds):
    """One common simplex root in dimension d; thresholds >=0.
    Return the level t=max thresholds and normalized atom mass there.
    """
    t=list(map(F,thresholds))
    if not t or min(t)<0:
        raise ValueError("need nonnegative levels for all d colors")
    return max(t),F(1,factorial(len(t)))


def simplex_power_profile(d,degrees):
    """Mass on the diagonal 0<t<T is coefficient*T**exponent.
    d is total number of slots, listed degrees are the nonempty released set.
    """
    if not 0<len(degrees)<=d:
        raise ValueError("nonempty release set of at most d slots required")
    degrees=tuple(map(F,degrees))
    if any(p<=1 for p in degrees):
        raise ValueError("release degrees must be >1")
    c=F(1,factorial(d))
    for p in degrees:
        c*=p
    return c,sum(p-1 for p in degrees)


if __name__=="__main__":
    e1,e2,e3=(1,0,0),(0,1,0),(0,0,1)
    O=([e1],[e2],[e1])
    P=([e2],[e3],[e3])
    profile=weighted_release_profile(O,P,(2,2,5))
    assert min(profile)==2 and profile[2]==((0,1),)
    tie=weighted_release_profile(O,P,(2,2,3))
    assert set(tie[2])=={(2,),(0,1)}
    assert simplex_shell_atom((1,4))==(4,F(1,2))
    assert simplex_power_profile(2,(3,4))==(6,5)
    print("A204: weighted releasing, ties and off-diagonal simplex-shell controls pass")
