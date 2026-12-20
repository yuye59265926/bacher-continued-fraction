"""Coherent subset transports on a union of two permutation matchings.

Exact rational rows, standard library only. A subset is a bit mask. Local
probability tables are keyed by a bit mask of nontrivial cycle labels; an
assignment is also a mask on those labels (one means take the forward shift).
Small finite verifier, not a scalable LP or network solver.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def bits(T):
    while T:
        b=T&-T
        yield b.bit_length()-1
        T^=b


def masks(n,j):
    for I in combinations(range(n),j):
        yield sum(1<<i for i in I)


def fixed_subsets(T,j):
    for I in combinations(tuple(bits(T)),j):
        yield sum(1<<i for i in I)


def nontrivial_cycles(tau):
    n=len(tau)
    if sorted(tau)!=list(range(n)):
        raise ValueError("tau must be a permutation on 0..n-1")
    L=[]
    seen=set()
    for i in range(n):
        if i in seen:
            continue
        C=[]
        j=i
        while j not in seen:
            seen.add(j)
            C.append(j)
            j=tau[j]
        if len(C)>1:
            L.append(tuple(C))
    return tuple(L)


def cycle_index(tau):
    C=nontrivial_cycles(tau)
    r={x:i for i,S in enumerate(C) for x in S}
    return C,r


def shift_subset(tau,r,A,s):
    return sum(1<<(tau[i] if i in r and s>>r[i]&1 else i) for i in bits(A))


def dropped_row(row,J):
    out=Counter()
    for s,w in row.items():
        out[s&J]+=w
    return dict((s,w) for s,w in out.items() if w)


def local_from_global(r,k,weights):
    if any(s<0 or s>=1<<r or w<0 for s,w in weights.items()) or sum(weights.values())!=1:
        raise ValueError("need a probability law over phase masks")
    W={s:Q(w) for s,w in weights.items() if w}
    return {I:dropped_row(W,I) for j in range(min(r,k)+1) for I in masks(r,j)}


def validate_local(r,k,nu):
    expect={S for j in range(min(r,k)+1) for S in masks(r,j)}
    if set(nu)!=expect:
        raise ValueError("local phase tables do not cover the expected subsets")
    for S,row in nu.items():
        if any(s<0 or s&~S or w<=0 for s,w in row.items()) or sum(row.values())!=1:
            raise ValueError("invalid phase table: use strictly positive entries")
        for i in bits(S):
            U=S^(1<<i)
            if dropped_row(row,U)!=nu[U]:
                raise ValueError("phase tables are not consistent")
    return True


def compile_kernels(tau,k,nu):
    C,r=cycle_index(tau)
    if not 1<=k<=len(tau):
        raise ValueError("need 1<=k<=n")
    validate_local(len(C),k,nu)
    K={}
    for j in range(1,k+1):
        L={}
        for A in masks(len(tau),j):
            I=0
            for x in bits(A):
                if x in r:
                    I|=1<<r[x]
            row=Counter()
            for s,w in nu[I].items():
                row[shift_subset(tau,r,A,s)]+=w
            L[A]=dict(row)
        K[j]=L
    return K


def transpose(L):
    R={i:{} for i in L}
    for i,row in L.items():
        for j,x in row.items():
            if j not in R:
                raise ValueError("column label outside layer")
            if x:
                R[j][i]=x
    return R


def audit_kernels(tau,K):
    """Audit base support, stochasticity and both full incidence identities."""
    n=len(tau); nontrivial_cycles(tau)
    k=max(K)
    if set(K)!=set(range(1,k+1)) or k>n:
        raise ValueError("invalid layer range")
    if set(K[1])!=set(masks(n,1)):
        raise ValueError("invalid singleton layer")
    for i,row in K[1].items():
        a=i.bit_length()-1
        if set(row)!={1<<a,1<<tau[a]}:
            raise ValueError("wrong positive singleton support for given tau")
    pairchecks=0
    for family in (K,{j:transpose(L) for j,L in K.items()}):
        for j,L in family.items():
            if set(L)!=set(masks(n,j)):
                raise ValueError("invalid set labels")
            for A,row in L.items():
                if any(x<=0 for x in row.values()) or sum(row.values())!=1:
                    raise ValueError("not sparse-stochastic")
                for l in range(1,j):
                    u,v=Counter(),Counter()
                    for B,x in row.items():
                        for J in fixed_subsets(B,l):
                            u[J]+=x
                    for I in fixed_subsets(A,l):
                        v.update(family[l][I])
                    if u!=v:
                        raise ValueError(f"incidence identity fails at {A}, {j}->{l}")
                    pairchecks+=1
    return pairchecks


def reconstruct(tau,K):
    """Audit, read canonical representatives, and recompile independently."""
    audit_kernels(tau,K)
    C,r=cycle_index(tau); k=max(K)
    nu={0:{0:Q(1)}}
    for j in range(1,min(len(C),k)+1):
        for S in masks(len(C),j):
            A=sum(1<<C[i][0] for i in bits(S))
            row=K[j][A]
            nu[S]={s:row[B] for t in range(j+1) for s in fixed_subsets(S,t)
                   if (B:=shift_subset(tau,r,A,s)) in row}
    if compile_kernels(tau,k,nu)!=K:
        raise ValueError("phase round trip failed")
    return nu


def balanced_local(r,k):
    """Local marginals of a balanced exchangeable k-bit law."""
    if not 1<=k<=r:
        raise ValueError("require 1<=k<=r")
    hset={k//2,(k+1)//2}
    nu={}
    for j in range(k+1):
        for S in masks(r,j):
            z={}
            for i in range(j+1):
                w=sum(Q(comb(k-j,h-i),comb(k,h)) for h in hset
                      if 0<=h-i<=k-j)/len(hset)
                if w:
                    z.update((s,w) for s in fixed_subsets(S,i))
            nu[S]=z
    return nu


def balanced_distance(r,k):
    """Sharp max-entry distance of balanced pair rows to true mixtures."""
    if not 2<=k<r:
        raise ValueError("require 2<=k<r")
    d=Q(2*(k//2)*((k+1)//2),k*(k-1))
    cap=Q(2*(r//2)*((r+1)//2),r*(r-1))
    return d,cap,max(Q(0),(d-cap)/2)


def degree_three_two_copy(tau,K):
    """If fair/half-integral and 3 levels audited, return two global maps."""
    if len(tau)<3 or max(K)<3:
        raise ValueError("need at least three coherent layers")
    if any((2*w).denominator!=1 for row in K[2].values() for w in row.values()):
        raise ValueError("second layer not half-integral")
    nu=reconstruct(tau,K)
    C,r=cycle_index(tau)
    if any(nu[1<<i]!={0:Q(1,2),1<<i:Q(1,2)} for i in range(len(C))):
        raise ValueError("not fair between the two matchings")
    s=0
    for i in range(1,len(C)):
        if (1<<i) in nu[1|(1<<i)]:
            s|=1<<i
    b=((1<<len(C))-1)^s
    if len(C):
        z={s:Q(1,2),b:Q(1,2)}
    else:
        z={0:Q(1)}
    if local_from_global(len(C),max(K),z)!=nu:
        raise ValueError("not a consistent pair of global masks")
    return tuple(tuple(tau[i] if i in r and m>>r[i]&1 else i
                       for i in range(len(tau))) for m in (s,b))


if __name__=="__main__":
    print("balanced k=3,r=5: local mismatch, global bound, sharp entry gap",
          balanced_distance(5,3))
