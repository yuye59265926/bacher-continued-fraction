"""Exact certificates for the shared-shear mixed-Hessian lift (#634).
Stdlib plus A156 curved_contact_bridge.py (basis and hall_deficits).
Tangent subspaces and Hessians use rational real coordinates. This is
a finite certificate checker, not a detector of unknown affine segments.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial
from curved_contact_bridge import basis, hall_deficits


def _vv(V,n):
    V=tuple(tuple(map(Q,v)) for v in V)
    if any(len(v)!=n for v in V):
        raise ValueError("ambient dimensions differ")
    return V


def _rank_family(slots,I):
    return len(basis(v for i in I for v in slots[i]))


def shear_hall_certificate(base, tightened, flags):
    """Validate the shared-flat/sign laws and return an exact merge proof.

    base[i], tightened[i] are tangent-space *annihilator* bases (not flats).
    flags[i] is '', '+', '-', or '+-' for normal activity. Tightened spaces
    of inactive slots must equal their base spaces. No external geometry
    is inferred. With Hall failure on both sides, 'witness' is one merged
    deficient tuple, and 'route' says which proof branch found it.
    """
    flags=tuple(flags)
    d=len(flags)
    if d<2 or any(f not in ("","+","-","+-") for f in flags):
        raise ValueError("invalid flags or ambient dimension")
    families=[]
    for sys in (base,tightened):
        sys=tuple(basis(_vv(v,d-1)) for v in sys)
        if len(sys)!=d:
            raise ValueError("need one family slot per ambient dimension")
        families.append(sys)
    base, tightened=families
    for i,(A,B) in enumerate(zip(base,tightened)):
        if len(basis(A+B))!=len(B) or (not flags[i] and len(A)!=len(B)):
            raise ValueError("incompatible base and tightened slot")
    sides={s:tuple(tightened[i] if s in f else base[i] for i,f in enumerate(flags))
           for s in ("+","-")}
    Isets=tuple(I for j in range(1,d+1) for I in combinations(range(d),j))
    for I in Isets:
        act={s for i in I for s in flags[i]}
        both=_rank_family(tightened,I)
        for s in act:
            if _rank_family(sides[s],I)!=both:
                raise ValueError(f"shared-flat law fails on {I} side {s}")
        if len(act)==2 and _rank_family(base,I)!=both:
            raise ValueError(f"opposite-sign law fails on {I}")
    normal=(Q(0),)*(d-1)+(Q(1),)

    def lift(fam,key):
        return tuple(tuple(v+(Q(0),) for v in V)+((normal,) if key(i) else ())
                     for i,V in enumerate(fam))
    sys={s:lift(sides[s],lambda i:s in flags[i]) for s in sides}
    merged=lift(tightened,lambda i:bool(flags[i]))
    defects={s:hall_deficits(sys[s]) for s in sides}
    md=dict(hall_deficits(merged))
    if not all(defects.values()):
        return dict(side=defects,merged=tuple(md.items()),witness=None,route="side-transversal")
    for s,S in defects.items():
        I,r=S[0]  # choose the canonical smallest witness on each side
        if any(s in flags[i] for i in I):
            assert md[I]==r
            return dict(side=defects,merged=tuple(md.items()),witness=I,route="active-side")
        if not any(flags[i] for i in I):
            assert md[I]==r
            return dict(side=defects,merged=tuple(md.items()),witness=I,route="all-inactive")
    I=defects["+"][0][0]
    J=defects["-"][0][0]
    T=tuple(sorted(set(I)&set(J)))
    U=tuple(sorted(set(I)|set(J)))
    if _rank_family(base,T)<len(T):
        assert T in md
        return dict(side=defects,merged=tuple(md.items()),witness=T,route="intersection")
    assert U in md
    return dict(side=defects,merged=tuple(md.items()),witness=U,route="union")


def _matrix(A,n):
    A=_vv(A,n)
    if len(A)!=n:
        raise ValueError("need square matrix")
    return A


def _det(M):
    if not M:
        return Q(1)
    return sum(((-1)**j)*x*_det([row[:j]+row[j+1:] for row in M[1:]])
               for j,x in enumerate(M[0]) if x)


def mixed_discriminant(matrices):
    """Normalized exact coefficient by column permutations. Toy-size cost."""
    matrices=tuple(matrices)
    n=len(matrices)
    L=tuple(_matrix(A,n) for A in matrices)
    return sum((_det([[L[p[j]][i][j] for j in range(n)] for i in range(n)])
                for p in permutations(range(n))),Q(0))/factorial(n)


def shear_hessian(A,G,grad,first,second):
    """(H_f, tangent Hessian, normal entry) at a non-seam point.
    A=H(a), G=H(g), grad=grad(g), first=phi'(t), second=phi''(t).
    """
    grad=tuple(map(Q,grad))
    n=len(grad)
    A,G=_matrix(A,n),_matrix(G,n)
    p,q=Q(first),Q(second)
    B=tuple(tuple(A[i][j]-p*G[i][j] for j in range(n)) for i in range(n))
    H=tuple(tuple(B[i][j]+q*grad[i]*grad[j] for j in range(n))+(-q*grad[i],)
            for i in range(n))
    return H+(tuple(-q*v for v in grad)+(q,),),B,q


def reduced_discriminant(tangent, normal):
    """After congruence shear, exactly one slot supplies the normal entry."""
    tangent=tuple(tangent)
    normal=tuple(map(Q,normal))
    if len(tangent)!=len(normal) or not normal:
        raise ValueError("family sizes differ")
    return sum((q*mixed_discriminant(tangent[:i]+tangent[i+1:])
                for i,q in enumerate(normal) if q),Q(0))/len(normal)


def reduced_discriminant_multi(tangent, normal_rows):
    """Exact multi-normal block expansion. Rows are slots, columns are normals."""
    tangent=tuple(tangent)
    d=len(tangent)
    R=tuple(tuple(map(Q,row)) for row in normal_rows)
    if len(R)!=d or not d:
        raise ValueError("family sizes differ")
    q=len(R[0])
    if not 0<q<d or any(len(row)!=q for row in R):
        raise ValueError("need 1 <= normals < dimension")
    from math import prod
    total=Q(0)
    for I in permutations(range(d),q):
        coeff=prod(R[i][j] for j,i in enumerate(I))
        if coeff:
            total+=coeff*mixed_discriminant(tuple(B for i,B in enumerate(tangent) if i not in I))
    return total*Q(factorial(d-q),factorial(d))
