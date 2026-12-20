"""Finite orbit and modular-rank certificate for near-reference Witt designs.

No external packages or remote calls. Blocks are bit masks. Two ATLAS
permutations are literal finite input; validity is checked by incidence.
"""
from collections import Counter
from itertools import combinations, permutations
from math import comb


def mask(I):
    return sum(1<<i for i in I)


def indices(T):
    while T:
        x=T&-T
        yield x.bit_length()-1
        T^=x


def cycles(n,C):
    p=list(range(n))
    for c in C:
        for i,j in zip(c,c[1:]+c[:1]):
            p[i]=j
    return tuple(p)


def act(T,p):
    return mask(p[i] for i in indices(T))


def orbit(T,G):
    seen={T}
    stack=[T]
    while stack:
        S=stack.pop()
        for p in G:
            R=act(S,p)
            if R not in seen:
                seen.add(R)
                stack.append(R)
    return seen


def orbit_partition(n,k,G):
    """Exact ordered decomposition; no need to enumerate the group itself."""
    if any(sorted(p)!=list(range(n)) for p in G):
        raise ValueError("generator is not a permutation")
    found=set()
    out=[]
    for I in combinations(range(n),k):
        S=mask(I)
        if S not in found:
            H=orbit(S,G)
            if H&found:
                raise ArithmeticError("not an orbit partition")
            out.append((S,H))
            found.update(H)
    if len(found)!=comb(n,k):
        raise ArithmeticError("incomplete partition")
    return out


def incidence_rows(blocks,t):
    rows={}
    for j,T in enumerate(sorted(set(blocks))):
        for I in combinations(tuple(indices(T)),t):
            rows.setdefault(I,[]).append(j)
    return rows


def modular_rank(rows,p):
    """Sparse exact row rank over prime field F_p; p must be prime."""
    if p==2:
        B={}
        for row in rows:
            x=mask(row)
            while x:
                j=x.bit_length()
                if j not in B:
                    B[j]=x
                    break
                x^=B[j]
        return len(B)
    B={}
    for row in rows:
        x={j:1 for j in row}
        while x:
            j=max(x)
            if j not in B:
                b=pow(x[j],-1,p)
                B[j]={i:(t*b)%p for i,t in x.items()}
                break
            b=x[j]
            for i,t in B[j].items():
                u=(x.get(i,0)-b*t)%p
                if u:
                    x[i]=u
                elif i in x:
                    del x[i]
    return len(B)


ATLAS_DATA=(
    ((1,2),(3,4),(7,8),(9,10),(13,14),(15,16),(19,20),(21,22)),
    ((1,16,11,3),(2,9,21,12),(4,5,8,23),(6,22,14,18),(13,20),(15,17)),
)
G=tuple(cycles(23,tuple(tuple(i-1 for i in s) for s in x)) for x in ATLAS_DATA)
NATIVE_RELABEL=(0,11,10,5,6,20,7,8,13,12,4,22,15,18,1,3,2,19,16,17,21,14,9)


def reference():
    return tuple(sorted(orbit(mask(i-1 for i in (1,2,3,4,5,11,17)),G)))


def adjacent_pair(T,P):
    return (T&mask(P)).bit_count()==1


def cut(W,P):
    return mask(i for i,T in enumerate(W) if adjacent_pair(T,P))


def support(W,T):
    # Unit normalized Witt kernel vanishes precisely at intersections 1 and 3.
    return mask(i for i,B in enumerate(W) if (B&T).bit_count() not in (1,3))


def perm_pool(W,perms):
    return {act(B,p) for p in perms for B in W}


def triangle_perms(J=(0,1,2)):
    for dest in permutations(J):
        p=list(range(23))
        for a,b in zip(J,dest):
            p[a]=b
        yield tuple(p)


def klein_perms(P=(0,1),Q=(2,3)):
    return [cycles(23,C) for C in ((),(P,),(Q,),(P,Q))]


def atlas_tables():
    """Recompute all 7-set orbits and their exact old-coordinate supports."""
    W=reference()
    assert len(W)==253
    rows=incidence_rows(W,4)
    assert len(rows)==8855 and {len(v) for v in rows.values()}=={1}
    all_parts=orbit_partition(23,7,G)
    H={support(W,R).bit_count():(R,X) for R,X in all_parts if R not in W}
    assert len(all_parts)==4 and len(H)==3
    assert {s:(S,len(X)) for s,(S,X) in H.items()}=={
        112:(1087,28336),131:(127,212520),176:(133167,4048)}
    N={S:support(W,S) for _,Hc in H.values() for S in Hc}
    assert all(N[S].bit_count()==s for s,(_,Hc) in H.items() for S in Hc)
    return W,H,N


def verify_local_atlas():
    """Return reproducible bounded-support witness counts, not a search API."""
    W,H,N=atlas_tables()
    assert len(orbit(1,G))==23 and len(orbit(mask((0,1,2)),G))==1771
    # The orbit on an ordered 4-tuple would suffice; here explicitly verify
    # transitivity on matchings of two disjoint pairs (three per 4-set).
    F=(mask((0,1)),mask((2,3)))
    seen={F}
    stack=[F]
    while stack:
        a,b=stack.pop()
        for p in G:
            J=tuple(sorted((act(a,p),act(b,p))))
            if J not in seen:
                seen.add(J)
                stack.append(J)
    assert len(seen)==3*comb(23,4)

    U=N[H[131][0]]
    assert len([S for S in H[131][1] if (U|N[S]).bit_count()<=176])==120
    assert len([S for S in H[112][1] if (U|N[S]).bit_count()<=176])==12*112
    C={P:cut(W,P) for P in combinations(range(23),2)}
    assert {len([S for S in H[112][1] if N[S]==C[(0,1)]])}=={112}
    small={P:U|v for P,v in C.items() if (U|v).bit_count()<=176}
    assert len(small)==12 and {u.bit_count() for u in small.values()}=={176}
    for P,Y in small.items():
        assert any(not set(P)&set(Q) and C[P]|x==Y for Q,x in C.items())

    V=N[H[176][0]]
    ext={S for S,x in N.items() if not (x&~V)}
    assert len(ext)==176 and all(N[S]==V for S in ext)
    assert all((S&T).bit_count() in (1,3) for S,T in combinations(ext,2))
    common={T for i,T in enumerate(W) if not V>>i&1}
    assert len(common)==77 and common=={T for T in W if T>>22&1}
    rows=incidence_rows(common|ext,4)
    assert len(rows)==8855 and all(len(row)==1 for row in rows.values())

    B=C[(0,1)]|C[(2,3)]
    assert B.bit_count()==176
    ext2={S for S,x in N.items() if not x&~B}
    K=perm_pool(W,klein_perms())
    assert set(W)|ext2==K and len(K)==525
    rankK=modular_rank(incidence_rows(K,4).values(),3)
    assert rankK==522

    L=perm_pool(W,triangle_perms())
    assert len(L)==589
    rankL=modular_rank(incidence_rows(L,4).values(),2)
    assert rankL==585
    return {"seven_sets":len(N)+len(W),"type131_neighbors_including_self":120,
            "type131_small_cuts":len(small),"pencil_exterior":len(ext),
            "klein_rank_mod3":rankK,"triangle_rank_mod2":rankL}


if __name__=="__main__":
    print(verify_local_atlas())
