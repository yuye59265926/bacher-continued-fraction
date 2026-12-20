"""Author replay for TV #589; keep beside cycle_coherence.py."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb

from cycle_coherence import (bits,masks,fixed_subsets,nontrivial_cycles,cycle_index,
    shift_subset,dropped_row,local_from_global,validate_local,compile_kernels,
    transpose,audit_kernels,reconstruct,balanced_local,balanced_distance,
    degree_three_two_copy)


def make_cycles(lengths):
    p=[]
    h=0
    for l in lengths:
        p.extend([*range(h+1,h+l),h])
        h+=l
    return tuple(p)


def shape(K):
    return tuple((j,len(L),sum(map(len,L.values()))) for j,L in K.items())


def mixed_round_trip():
    tau=make_cycles((2,3,4,1))
    assert tuple(map(len,nontrivial_cycles(tau)))==(2,3,4)
    nu=local_from_global(3,4,{s:Q(s+1,36) for s in range(8)})
    K=compile_kernels(tau,4,nu)
    assert reconstruct(tau,K)==nu
    p=tuple(nu[1<<i][1<<i] for i in range(3))
    assert len(set(p))==3 and all(x!=Q(1,2) for x in p)
    return audit_kernels(tau,K),shape(K)


def balanced_cases():
    totals=[]
    for r,k in ((3,2),(5,3),(5,4),(7,5)):
        tau=make_cycles((2,)*r)
        nu=balanced_local(r,k)
        assert validate_local(r,k,nu)
        # The larger case validates the complete local law and tests the
        # first three compiled subset layers; the others audit all layers.
        h=k if r<=5 else 3
        z={S:y for S,y in nu.items() if S.bit_count()<=h}
        K=compile_kernels(tau,h,z)
        assert reconstruct(tau,K)==z
        d,b,eps=balanced_distance(r,k)
        assert d>b
        pair=nu[3]
        assert pair.get(1,0)+pair.get(2,0)==d
        u={S:y for S,y in balanced_local(r,r).items() if S.bit_count()<=2}
        B=compile_kernels(tau,2,u)[2]
        a=K[2]
        diff=max(abs(row.get(j,0)-B[i].get(j,0))
                 for i,row in a.items() for j in row.keys()|B[i].keys())
        assert diff==eps
        totals.append((r,k,audit_kernels(tau,K),d,b,eps))
    return totals


def two_copy_and_bad_case():
    tau=make_cycles((2,3,2,2))
    a,b=5,10
    nu=local_from_global(4,4,{a:Q(1,2),b:Q(1,2)})
    K=compile_kernels(tau,4,nu)
    C,r=cycle_index(tau)
    maps={tuple(tau[i] if s>>r[i]&1 else i for i in range(len(tau))) for s in (a,b)}
    assert set(degree_three_two_copy(tau,K))==maps
    tau=make_cycles((2,)*3)
    K=compile_kernels(tau,2,balanced_local(3,2))
    assert all((2*w).denominator==1 for row in K[2].values() for w in row.values())
    assert 3*balanced_distance(3,2)[0]>2
    return shape(K)


def forward_only_counter():
    tau=make_cycles((2,2)); C,r=cycle_index(tau)
    K=compile_kernels(tau,2,balanced_local(2,2))
    for A in masks(4,2):
        if A&3 and A&12:
            x=min(bits(A))
            K[2][A]={shift_subset(tau,r,A,s1+2*(s1^x)):Q(1,2)
                     for s1 in (0,1)}
    assert all(sum(row.values())==1 for L in K.values() for row in transpose(L).values())
    for A,row in K[2].items():
        u,v=Counter(),Counter()
        for B,x in row.items():
            for j in fixed_subsets(B,1):u[j]+=x
        for i in fixed_subsets(A,1):v.update(K[1][i])
        assert u==v
    try:
        audit_kernels(tau,K)
    except ValueError as e:
        assert "incidence identity fails" in str(e)
    else:
        raise AssertionError("transpose identity must fail")
    return tuple(tuple(sorted(row.items())) for _,row in sorted(K[2].items()))



def witt_five_patch():
    # Real-affine compatibility at five points not in any one heptad.
    from itertools import permutations
    from local_design_atlas import (G,indices,orbit_partition,reference,
        incidence_rows,modular_rank,perm_pool)
    W=reference()
    orb=orbit_partition(23,5,G)
    assert [(S,len(A),sum(B&S==S for B in W)) for S,A in orb]==[
        (31,5313,1),(47,28336,0)]
    F=tuple(indices(47))
    maps=[]
    for J in permutations(F):
        p=list(range(23))
        for x,y in zip(F,J):p[x]=y
        maps.append(tuple(p))
    U=perm_pool(W,maps)
    assert len(U)==1733 and modular_rank(incidence_rows(U,4).values(),5)==1692
    rows={}
    for col,p in enumerate(permutations(range(5))):
        for j in (1,2):
            for S in combinations(range(5),j):
                rows.setdefault((S,tuple(sorted(p[i] for i in S))),[]).append(col)
    assert len(rows)==125 and modular_rank(rows.values(),5)==42
    return 1733,1692,42

if __name__=="__main__":
    print("mixed round trip",mixed_round_trip())
    print("balanced layers; local mismatch / global cap / max-entry gap",balanced_cases())
    print("three-cycle obstruction and valid two-copy recovery",two_copy_and_bad_case())
    print("forward-only countercontrol",forward_only_counter())
    print("nonheptad five-point Witt patch",witt_five_patch())
    print("author replay passed")
