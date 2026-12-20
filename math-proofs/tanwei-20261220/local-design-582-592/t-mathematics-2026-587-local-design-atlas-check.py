"""Author replay for TV #587; keep beside local_design_atlas.py."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb

from local_design_atlas import (G,NATIVE_RELABEL,mask,act,orbit,cycles,
    reference,support,cut,incidence_rows,perm_pool,klein_perms,triangle_perms,
    modular_rank,verify_local_atlas)


def verify_positive(W,V,extra):
    assert len(V)==253 and len(V-set(W))==extra
    for t in (Q(1),Q(2,5)):
        mix={B:((1-t)*(B in W)+t*(B in V))/253 for B in set(W)|V}
        q=Counter()
        rows=incidence_rows(mix,4)
        vals=[mix[B] for B in sorted(mix)]
        for T,js in rows.items():
            q[sum(vals[j] for j in js)]+=1
        assert q=={Q(1,253):8855}


def verify_models():
    W=set(reference())
    affine_seed=(0,1,3,12,15,21,22)
    v={mask((a*i+b)%23 for i in affine_seed)
       for a in {x*x%23 for x in range(1,23)} for b in range(23)}
    assert {act(B,NATIVE_RELABEL) for B in W}==v
    sw=next(p for p in klein_perms() if p[0]==1 and p[2]==2)
    dw=next(p for p in klein_perms() if p[0]==1 and p[2]==3)
    cy=cycles(23,((0,1,2),))
    for p,r in ((sw,112),(cy,168),(dw,176)):
        verify_positive(W,{act(B,p) for B in W},r)

    W0=tuple(sorted(W))
    U=support(W0,133167)
    z={B for i,B in enumerate(W0) if not U>>i&1}
    J={S for S in orbit(133167,G) if support(W0,S)==U}
    verify_positive(W,z|J,176)
    assert len(orbit(1,G))==23 and len(orbit(mask((0,1,2)),G))==1771

    for size,p in ((525,3),(589,2)):
        perms=klein_perms() if size==525 else tuple(triangle_perms())
        pool=perm_pool(W,perms)
        rows=incidence_rows(pool,4).values()
        # A rank deficiency over one prime is not a rational nullity proof.
        if p==3:
            assert modular_rank(rows,2)==517
        assert len(pool)-modular_rank(rows,p)==(3 if size==525 else 4)

    # Two different nonidentity family choices cannot give an extra-positive
    # support of size <=176 in this Klein pool.
    V=[{act(B,p) for B in W}-W for p in klein_perms() if p!=tuple(range(23))]
    assert sorted(map(len,V))==[112,112,176]
    assert {len(A|B) for A,B in combinations(V,2)}=={224}
    # A 3-edge star (not a triangle) already forces 200 old coordinates.
    stars=cut(W0,(0,1))|cut(W0,(0,2))|cut(W0,(0,3))
    assert stars.bit_count()==200
    return {253:1,141:comb(23,2),85:2*comb(23,3),77:3*comb(23,4)+23}


if __name__=="__main__":
    print(verify_local_atlas())
    print("number of exact unweighted systems by common blocks:",verify_models())
    print("author replay passed")
