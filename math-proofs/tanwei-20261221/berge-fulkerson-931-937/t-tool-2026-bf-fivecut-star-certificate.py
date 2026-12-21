"""A454: five-cut Berge--Fulkerson star-switch certificate.

A profile is a sorted six-tuple of bit masks of the five ordered ports,
with one boundary mask per matching. A menu may be incomplete: the
certificate only uses known-present profiles. Absence is not certified.
"""
from itertools import combinations,combinations_with_replacement
from collections import defaultdict

N=5;ALL=(1<<N)-1;BITS=tuple(1<<i for i in range(N))
STAR=tuple(sorted(BITS+(ALL,)))

def edge(indices):
    return sum(1<<(i-1) for i in set(indices))

def type_ii(a,b):
    """a,b are the masks of the two omitted port pairs."""
    if any(x<=0 or x>ALL or x.bit_count()!=2 for x in (a,b)):
        raise ValueError("an omitted pair must have exactly two ports")
    return tuple(sorted((ALL^a,ALL^b)+tuple(q for e in (a,b) for q in BITS if q&e)))

TYPES=(STAR,)+tuple(type_ii(a,b) for a,b in combinations_with_replacement(
                      tuple(x|y for x,y in combinations(BITS,2)),2))

def omitted(P):
    return tuple(sorted(tuple(i+1 for i,q in enumerate(BITS) if not x&q)
                        for x in P if x.bit_count()==3))

def star_switches(s):
    """All boundary profiles (three), any actual 5-pole with STAR has
    at least one of them for every chosen singleton port s."""
    if not 1<=s<=N:raise ValueError("port numbering starts at one")
    q=1<<(s-1);S=ALL^q
    return frozenset(type_ii(a,S^a) for a in range(1,1<<N)
                     if a.bit_count()==2 and a&S==a)

def sufficient_gluing(A,B):
    """If menu common or a star squeeze proves a common profile,
    return a certificate. None means unknown, not impossible."""
    A,B=set(A),set(B)
    if A&B:return ('common',min(A&B))
    for j,(X,Y) in enumerate(((A,B),(B,A))):
        if STAR in X:
            for s in range(1,6):
                U=star_switches(s)
                if U<=Y:return ('star',j,s,tuple(sorted(U)))
    return None

def real_pole_menu(n,E,ports):
    """Exact BF profiles of a small cubic five-pole with internal edges
    and five stub vertices in chosen order. Edges have separate indices
    (parallel edges allowed), but no internal loop. Meet-in-middle."""
    if n<1 or len(ports)!=5:raise ValueError("not a five-pole")
    m=len(E);A=[[] for _ in range(n)]
    for i,(a,b) in enumerate(E):
        if not 0<=a<n or not 0<=b<n or a==b:raise ValueError("bad internal edge")
        A[a].append((1<<b,1<<i));A[b].append((1<<a,1<<i))
    for i,a in enumerate(ports,m):
        if not 0<=a<n:raise ValueError("bad stub vertex")
        A[a].append((0,1<<i))
    if any(len(R)!=3 for R in A):raise ValueError("not cubic")
    def mat(L,B):
        if not L:
            yield B;return
        q=L&-L;L^=q;j=q.bit_length()-1
        for a,b in A[j]:
            if not a or a&L:yield from mat(L^a,B|b)
    mats=tuple(mat((1<<n)-1,0))
    half=defaultdict(set);U=(1<<(m+5))-1
    for a,b,c in combinations_with_replacement(mats,3):
        if a&b&c:continue
        gone=a|b|c;twice=(a&b)|(b&c)|(a&c)
        half[(U^gone,twice)].add(tuple(sorted((a>>m,b>>m,c>>m))))
    result=set()
    for (zero,two),X in half.items():
        for Y in half.get((two,zero),()):
            for x in X:result.add(tuple(sorted(x+Y)))
    return frozenset(result)
