"""A324: triple-cover budgets versus connected complete 3-way panels.
Exact standard-library set and integer arithmetic. No general Turan solver.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def triples(E):
    H=frozenset(tuple(sorted(e)) for e in E)
    if any(len(e)!=3 or len(set(e))!=3 for e in H):
        raise ValueError("3-uniform simple hyperedge set required")
    return H


def independent_witness(n,ell,E):
    """First live ell-set with no selected triple. Exact, potentially exponential."""
    if not 4<=ell<=n:
        raise ValueError("4<=ell<=n required")
    E=triples(E)
    if any(e[0]<0 or e[-1]>=n for e in E):
        raise ValueError("vertex outside ground set")
    for S in combinations(range(n),ell):
        if not any(t in E for t in combinations(S,3)):
            return S
    return None


def shadow(n,E):
    out=[set() for _ in range(n)]
    for e in triples(E):
        for i,j in combinations(e,2):
            out[i].add(j); out[j].add(i)
    return out


def four_panel_certificate(n,E):
    """Necessary and sufficient for exactly four active coordinates."""
    E=triples(E)
    unc=independent_witness(n,4,E)
    if unc is not None:
        return {"kind":"no live triple","active":unc}
    S=shadow(n,E)
    for i,N in enumerate(S):
        M=sorted(set(range(n))-N-{i})
        if len(M)>=3:
            T=tuple(M[:3])
            assert T in E # independent_witness already excluded no-triple case
            return {"kind":"shadow isolated","active":tuple(sorted((i,)+T)),"vertex":i,"triple":T}
    return {"kind":"valid","shadow_min_degree":min(map(len,S))}


def star_complete(n,E,pivot=0):
    """Cover costs at most C(n-1,2) additional triples; guarantees full shadow.
    Does not by itself verify the input covers all the desired live subsets.
    """
    if not 0<=pivot<n:
        raise ValueError("bad pivot")
    return triples(E)|triples((pivot,)+p for p in combinations((i for i in range(n) if i!=pivot),2))


def balanced_cover(n):
    """Classical Turan (3,4) cover: all same-color triples and cyclic 2+1."""
    a,b=divmod(n,3)
    P=tuple(i for i in range(3) for _ in range(a+(i<b)))
    def include(e):
        z=tuple(P[i] for i in e)
        M=set(z)
        if len(M)==1:
            return True
        if len(M)==3:
            return False
        p=next(t for t in M if z.count(t)==2)
        q=next(t for t in M if t!=p)
        return (p+2)%3==q
    return frozenset(e for e in combinations(range(n),3) if include(e))


def balanced_count(n):
    a,b=divmod(n,3)
    P=[a+int(i<b) for i in range(3)]
    return sum(comb(t,3)+comb(t,2)*P[(i+2)%3] for i,t in enumerate(P))


def degrees(n,E):
    d=[0]*n
    pair={}
    for e in triples(E):
        for i in e:
            d[i]+=1
        for p in combinations(e,2):
            pair[p]=pair.get(p,0)+1
    return d,pair


def clone_cover(n,E,x,z,omit=None):
    """Preserve 4-cover property by replacing x by a clone of z.
    Copy z-link away from x,z; add xz-v for all v outside x,z except omit.
    If omit=(u,v), verify z-u-v is already selected. If no such pair, omit
    a singleton. Other x-incidences are removed. Returns only the new cover.
    """
    E=triples(E)
    R=set(range(n))-{x,z}
    if x==z or x not in range(n) or z not in range(n):
        raise ValueError("distinct valid vertices required")
    if omit is None:
        omit=next((p for p in combinations(sorted(R),2) if tuple(sorted((z,)+p)) in E),
                  (min(R),))
    omit=tuple(omit)
    if not set(omit)<=R or len(set(omit))!=len(omit) or not 1<=len(omit)<=2:
        raise ValueError("bad omitted cross pairs")
    if len(omit)==2 and tuple(sorted((z,)+omit)) not in E:
        raise ValueError("two omitted vertices must already be an edge in the z-link")
    out={e for e in E if x not in e}
    for e in E:
        if z in e and x not in e:
            out.add(tuple(sorted(x if i==z else i for i in e)))
    out.update(tuple(sorted((x,z,i))) for i in R-set(omit))
    return frozenset(out)


def strict_gap_step(n,E):
    """Improve at a missing shadow pair if averaged clone test succeeds."""
    E=triples(E)
    d,p=degrees(n,E)
    miss=next((e for e in combinations(range(n),2) if e not in p),None)
    if miss is None:
        return E,{"kind":"full shadow"}
    x=max(miss,key=lambda i:d[i])
    z=min((i for i in range(n) if i!=x),key=lambda i:d[i]-p.get(tuple(sorted((i,x))),0))
    E1=clone_cover(n,E,x,z)
    if len(E1)>=len(E):
        return E,{"kind":"no strict step","pair":miss,"x":x,"base":z}
    return E1,{"kind":"strict step","pair":miss,"x":x,"base":z,"saved":len(E)-len(E1)}


def repair_four(n,E,verify=True):
    """For n>=23, convert any four-cover to a full-shadow four-cover
    without increasing the number of triples. Global minimum not computed.
    """
    if n<23:
        raise ValueError("no bounded-cost theorem asserted for n<23")
    E=triples(E)
    if verify and independent_witness(n,4,E) is not None:
        raise ValueError("not a four-cover")
    if len(E)>balanced_count(n):
        return balanced_cover(n),("balanced fallback",)
    trace=[]
    while True:
        E1,f=strict_gap_step(n,E)
        if f["kind"]=="full shadow":
            break
        if f["kind"]!="strict step":
            raise AssertionError("averaged bound violated")
        trace.append(f)
        E=E1
    return E,tuple(trace)


def tiny_exact(n,ell=4):
    """Author cross-check, n<=6 only; exact min cover and min live panel counts."""
    if not 4<=ell<=n<=6:
        raise ValueError("only independent tiny replay")
    T=tuple(combinations(range(n),3))
    W=tuple(combinations(range(n),ell))
    hit=tuple(sum(1<<j for j,S in enumerate(W) if set(e)<=set(S)) for e in T)
    full=(1<<len(W))-1
    p=None
    for k in range(len(T)+1):
        for J in combinations(range(len(T)),k):
            u=0
            for j in J:
                u|=hit[j]
            if u!=full:
                continue
            if p is None:
                p=k
            E=tuple(T[i] for i in J)
            G=shadow(n,E)
            works=True
            for S in W:
                seen={S[0]}
                Q=[S[0]]
                for i in Q:
                    for j in G[i].intersection(S)-seen:
                        seen.add(j)
                        Q.append(j)
                if len(seen)!=ell:
                    works=False
                    break
            if works:
                return p,k,E
    raise AssertionError("all triples must work")

def ma_zhao_five_live_gain(e=F(23,10**9)):
    """Arithmetic only, from arXiv:2612.29241v1 Section 2 eq. (3).
    Returns exact gain for their forbidden-clique construction and sufficient
    first n with 3/n strictly smaller than gain for the generic star repair.
    Does not independently prove the authors' structural lemma.
    """
    e=F(e)
    S=F(1,2)-316*e
    if e<=0 or S<=0 or F(1,2)-79*e<=0:
        raise ValueError("class weights must be positive")
    eta=389*e/(2*S)
    if not 0<eta<F(1,2):
        raise ValueError("red probability not in (0,1/2)")
    delta=162*e**3-3*S*(eta*152*e)**2
    if delta<=0:
        raise ValueError("no strict density gain")
    return delta,3//delta+1
