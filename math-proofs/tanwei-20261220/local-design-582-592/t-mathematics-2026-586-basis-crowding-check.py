"""Author replay for TV #586; keep next to basis_crowding.py."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, islice
from math import comb

from basis_crowding import (bits,masks,swapped,incidence,crowding,robust_caps,
    WITT_NUM,witt_reference,witt_num,plane_prime,plane_num,swap_mixture,
    classify_witt_130)


def profile_from_top(n5,n6):
    n=[0]*5+[n5,n6]
    for j,lam in reversed(tuple(enumerate((253,77,21,5,1)))):
        n[j]=comb(7,j)*lam-sum(comb(i,j)*n[i] for i in range(j+1,7))
    return tuple(n)


def witt_check():
    W=witt_reference()
    base=set(W)
    assert incidence(23,7,4,{T:Q(1,253) for T in W})
    D={p:frozenset(i for i,S in enumerate(W)
                 if bool(S&(1<<p[0]))!=bool(S&(1<<p[1])))
       for p in combinations(range(23),2)}
    assert {len(z) for z in D.values()}=={112}
    assert len(set(D.values()))==253
    union=Counter()
    for p,q in combinations(D,2):
        K=len(D[p]|D[q])
        assert K==(168 if set(p)&set(q) else 176)
        union[K]+=1
    totals=Counter()
    for T in masks(23,7):
        if T in base:
            continue
        z=[0]*7
        for S in W:
            z[(T&S).bit_count()]+=1
        assert tuple(z)==profile_from_top(z[5],z[6])
        s=253-z[1]-z[3]
        totals[s]+=1
        if s==112:
            N,=[S for S in W if (S&T).bit_count()==6]
            p=tuple(x.bit_length()-1 for x in bits(T^N))
            assert frozenset(i for i,S in enumerate(W)
                           if WITT_NUM[(S&T).bit_count()])==D[p]
    assert totals=={112:28336,131:212520,176:4048}
    for theta in (Q(2,5),Q(1)):
        C=swap_mixture(W,0,1,theta)
        assert incidence(23,7,4,C) and classify_witt_130(C,W)==((0,1),theta)
        assert len(C)==(365 if theta<1 else 253)
        assert len(base & C.keys())==(253 if theta<1 else 141)
    J=sorted(swapped(W,0,1)-base)
    rows=[witt_num(T,W) for T in J]
    U,m=crowding(rows)
    assert len(U)==m==112 and all(z[i] for z in rows for i in U)
    for i,j in combinations(range(len(J)),2):
        assert sum(a*b for a,b in zip(rows[i],rows[j]))==0
    assert {sum(a*a for a in z) for z in rows}=={24**2}
    U,m=crowding(rows[:-1])
    assert len(U)==112 and m==111
    # Two near-swap outside families cannot coexist with m<=130.
    U,m=crowding([rows[0],witt_num(min(swapped(W,0,2)-base),W)])
    assert (len(U),m)==(168,2)
    return totals,union


def plane_check():
    counts=[]
    for q in (2,3,5):
        W=plane_prime(q)
        base=set(W); v=q*q+q+1
        assert len(W)==v and incidence(v,q+1,2,{T:Q(1,v) for T in W})
        S=(masks(v,q+1) if q<=3 else tuple(islice(masks(v,q+1),4096))+
           tuple(swapped(W,0,1)-base))
        ctr=Counter()
        for T in S:
            if T in base:
                continue
            u=plane_num(T,W)
            s=sum(x!=0 for x in u)
            assert s>=2*q and (s==2*q)==any((T&B).bit_count()==q for B in W)
            ctr[s]+=1
        for p,r in combinations(range(v),2):
            P=swapped(W,p,r)
            J=P-base
            assert len(J)==2*q
            idx,c=crowding(plane_num(T,W) for T in J)
            assert c==len(idx)==2*q
        assert incidence(v,q+1,2,swap_mixture(W,0,1,Q(4,7)))
        counts.append((q,sum(ctr.values())))
    return counts


def robust_check():
    W=witt_reference()
    J=swapped(W,0,1)-set(W)
    T=min(J)
    b=Q(1,10**10)
    mu=Q(1,24); D=253
    # A single extra of normalized covariance weight b gives ||E||=b.
    tau=b
    per,total=robust_caps(tau,mu,1,D)
    assert b/D<=per==total
    C=swap_mixture(W,0,1,Q(3,7))
    # Add a light outside vector in a different swap, plus signed changes
    # to two positive old coefficients; all final weights stay nonnegative.
    V=min(swapped(W,0,2)-set(W))
    assert V not in C
    C[V]=b/D
    C[W[0]]+=b/D
    C[W[1]]-=b/D
    tau=3*b
    outside=set(C)-set(W)
    h={T for T in outside if D*C[T]>2*tau/mu**2}
    assert h==J
    assert (len(outside),len(h))==(113,112)
    # Direct row-sum control in the reference basis for the collapsed plan.
    z=[Q(x,24) for x in witt_num(V,W)]
    err=[[b*x*y + (b if i==j==0 else -b if i==j==1 else 0)
          for j,y in enumerate(z)] for i,x in enumerate(z)]
    assert max(abs(x) for row in err for x in row)<=tau
    assert sum(C.values())==1+b/D


if __name__=="__main__":
    typ,cut=witt_check()
    print("all Witt outsiders:",sum(typ.values()),dict(sorted(typ.items())))
    print("cut union sizes:",dict(sorted(cut.items())))
    print("projective checks:",plane_check())
    robust_check()
    print("author replay passed")
