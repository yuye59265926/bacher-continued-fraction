"""Author replay for TV #588. Needs split_transport.py, local_design_atlas.py."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement,permutations,product

from local_design_atlas import G,mask,orbit,reference,incidence_rows,modular_rank
from split_transport import (PART,PERMS,admissible,point_table,split_table,
    perm_data,perm_action,compile_weights,fractional_vertex,directed_separation,
    closest_mixture,joint_mixture,index_two_decomposition)


def audit_reference_and_vertex():
    W=reference();F=(0,1,2,3)
    assert len(orbit(mask(F),G))==8855
    patch=mask(F)
    assert Counter((S&patch).bit_count() for S in W)=={0:52,1:112,2:72,3:16,4:1}
    S=set()
    for p in PERMS:
        P,T,M=perm_data(p)
        assert admissible(T,M) and point_table(T)==P
        R=split_table(T,M)
        assert all(q==(perm_action(A,p)==B) for (A,B),q in R.items())
        S.update(compile_weights(W,F,T,M))
    assert len(S)==997 and modular_rank(incidence_rows(S,4).values(),5)==984
    T,M=fractional_vertex()
    A=compile_weights(W,F,T,M)
    assert A.keys()<=S and len(A)==653
    assert Counter(A.values())=={Q(3,759):53,Q(1,759):600}
    assert len(set(A)&set(W))==53
    multiplicities=[759*A[B] for B in sorted(A)]
    rows=incidence_rows(A,4)
    assert len(rows)==8855 and {sum(multiplicities[i] for i in r) for r in rows.values()}=={3}
    assert modular_rank(rows.values(),5)==653
    return len(S),len(A)


def audit_distance():
    T,M=fractional_vertex()
    P=point_table(T)
    assert directed_separation(P,M)==-2
    assert all(directed_separation(Pp,Mp)>=0 for Pp,_,Mp in map(perm_data,PERMS))
    mix=closest_mixture()
    assert set(mix.values())=={Q(2,27),Q(1,18),Q(1,9)} and sum(mix.values())==1
    QP,QM=joint_mixture(mix)
    assert max(abs(x-y) for A,B in ((P,QP),(M,QM))
               for a,b in zip(A,B) for x,y in zip(a,b))==Q(1,9)
    assert directed_separation(QP,QM)==0


def exhaust_index_two():
    P3=tuple(permutations(range(3)))
    good=set()
    tests=0
    for a,b in combinations_with_replacement(P3,2):
        M=tuple(tuple((Q(a[i]==j)+Q(b[i]==j))/2 for j in range(3)) for i in range(3))
        opts=[(0,) if m==0 else (-m,m) if m==Q(1,2) else (-1,0,1)
              for r in M for m in r]
        for rr in product(*opts):
            tests+=1
            T=tuple(tuple(rr[3*i+j] for j in range(3)) for i in range(3))
            if admissible(T,M):
                P=point_table(T)
                # Half-integrality of both patch tables, not T alone.
                if all((2*x).denominator==1 for row in P for x in row):
                    p,q=index_two_decomposition(T,M)
                    assert p in PERMS and q in PERMS
                    good.add((p,q))
    assert len(good)==300
    return tests,len(good)


if __name__=="__main__":
    print("full pool and fractional support",audit_reference_and_vertex())
    print("sharp distance to joint permutation hull",Q(1,9))
    audit_distance()
    print("index-two candidates and verified pairs",exhaust_index_two())
    print("author replay passed")
