"""Author replay for TV #590; requires witt_five_transport and local_design_atlas."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb

from local_design_atlas import G,indices,orbit_partition,reference,incidence_rows,modular_rank
from witt_five_transport import (PAIRS,H,K,KI,zeros,eye,add,prod,tr,branches,
    dim81_directions,groups,compile_slice,two_matching_columns,explicit_fractional_parameters)


def weighted_rows(U,rows):
    types=sorted(set(U.values()))
    t={k:i for i,k in enumerate(types)}
    tags=[t[U[B]] for B in sorted(U)]
    R={tuple(sorted(Counter(tags[j] for j in row).items())) for row in rows}
    return R


def check_affine():
    W=reference();F=tuple(range(5))
    assert [(A,len(O),sum(B&A==A for B in W)) for A,O in orbit_partition(23,5,G)]==[
        (31,5313,1),(47,28336,0)]
    U=groups(W,F)
    assert len(U)==1733 and prod(K,KI)==eye(10)
    rows=incidence_rows(U,4)
    assert len(rows)==8855 and modular_rank(rows.values(),5)==1652
    compressed=weighted_rows(U,rows.values())
    assert len(compressed)==521
    types=sorted(set(U.values()))
    assert Counter(h for h,i,j in types)=={0:1,1:25,2:100,3:100,4:100}
    # Fixed traces and both singleton traces use common formula entries.
    ds=tuple(dim81_directions())
    assert len(ds)==81
    for P,N,D in ds:
        Q0=branches(N,D)
        t=(None,P,*Q0)
        v=[t[h][i][j] if h else 0 for h,i,j in types]
        assert all(sum(v[j]*multiplicity for j,multiplicity in r)==0
                   for r in compressed)
    o=compile_slice(U,eye(5),eye(10),zeros(10,10))
    assert {B for B,w in o.items() if w}==set(W)

    P,N,D=explicit_fractional_parameters()
    w=compile_slice(U,P,N,D)
    y=[w[B] for B in sorted(U)]
    assert min(y)>=0 and max(y)<=1
    assert all(sum(y[j] for j in r)==1 for r in rows.values())
    assert Counter(y)=={Q(1,10):1008,Q(1,5):596,Q(0):96,Q(1):33}
    X,Y,Z=branches(N,D)
    assert X!=Y and prod(X,H)==prod(H,P) and prod(Y,H)==prod(H,P) and prod(Z,H)==prod(H,P)
    return len(U),len(compressed),len(ds)


def small_ranks():
    # Representatives for all cycle structures on 5 labels.
    cases=(
        ((0,1,2,3,4),0,0),
        ((1,0,2,3,4),0,0),
        ((1,0,3,2,4),4,2),
        ((1,2,0,3,4),0,0),
        ((1,2,0,4,3),6,1),
        ((1,2,3,0,4),2,0),
        ((1,2,3,4,0),5,0),
    )
    result=[]
    for p,r,d in cases:
        F,cols=two_matching_columns(p)
        S=list(zip(*cols))
        assert len(F)==r and len(cols)==6*r
        # Use integer field reduction, respecting minus signs and twos.
        rank=rank_field(S,7)
        assert rank==6*r-d
        if d:
            u=tuple(x for i in range(3*r) for x in (1,0))
            assert all(sum(a*b for a,b in zip(row,u))==0 for row in S)
        if d==2:
            v=tuple(x for i in range(3) for j in range(r)
                    for x in ((0,1) if j in (0,3) else (1,-1)))
            assert v!=u and all(sum(a*b for a,b in zip(row,v))==0 for row in S)
        result.append((r,rank,d))
    return result


def rank_field(A,p):
    B={}
    for row in A:
        c={i:int(x)%p for i,x in enumerate(row) if x}
        c={i:x for i,x in c.items() if x}
        while c:
            j=max(c)
            if j not in B:
                u=pow(c[j],-1,p)
                B[j]={i:x*u%p for i,x in c.items()}
                break
            u=c[j]
            for i,x in B[j].items():
                y=(c.get(i,0)-u*x)%p
                if y:
                    c[i]=y
                else:
                    c.pop(i,None)
    return len(B)


if __name__=="__main__":
    print("atlas and affine directions",check_affine())
    print("flexible rows, rank mod 7, nullity",small_ranks())
    print("author replay passed")
