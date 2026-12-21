"""A297: two-level cubic code for a small signed (partial) matching family.

Only simulation and finite codebook auditing. Requires exact normalized
third-moment values; does not estimate them from a noisy trace or actuate.
Enumeration is deliberately limited to 2..8 groups.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations,product
import random


def _q(x):
    if isinstance(x,float):
        raise ValueError("supply exact int, Fraction or decimal string")
    return F(x)


def pairs(s,partial=True):
    if not 2<=s<=8:
        raise ValueError("prototype enumeration is limited to 2..8 groups")
    if not partial and s%2:
        raise ValueError("a perfect matching needs even group count")
    def rec(left):
        if not left:
            yield ()
            return
        u=left[0]
        if partial:
            yield from rec(left[1:])
        for v in left[1:]:
            remain=tuple(w for w in left[1:] if w!=v)
            for tail in rec(remain):
                yield ((u,v,-1),)+tail
                yield ((u,v,1),)+tail
    yield from rec(tuple(range(s)))


def design(groups,rows,seed):
    """Seeded independent two-level rows; verification is a separate step."""
    if groups<2 or rows<1:
        raise ValueError("at least two groups and one row required")
    r=random.Random(seed)
    return tuple(tuple(1+r.randrange(2) for _ in range(groups)) for _ in range(rows))


def word(matching,levels):
    """Predicted normalized cubic differences for the given two-level rows."""
    M=tuple(matching)
    return tuple(sum(sign*d[i]*d[j] for i,j,sign in M) for d in levels)


def _pack(xs,s):
    cap=4*(s//2)
    return int.from_bytes(bytes(x+128 if -cap<=x<=cap else 255 for x in xs),"little")


def _distance(u,v,mask):
    x=u^v
    x|=x>>1
    x|=x>>2
    x|=x>>4
    return (x&mask).bit_count()


@dataclass(frozen=True)
class Code:
    rows: tuple
    s: int
    candidates: tuple
    packed_words: tuple
    mask: int


@dataclass(frozen=True)
class Audit:
    distance: int
    witness: tuple


@dataclass(frozen=True)
class Decode:
    distance: int
    matchings: tuple


def codebook(levels,partial=True):
    L=tuple(tuple(d) for d in levels)
    if not L or len(L[0])<2 or any(len(d)!=len(L[0]) or any(v not in (1,2) for v in d) for d in L):
        raise ValueError("a nonempty rectangular matrix of levels 1 and 2 is required")
    s=len(L[0])
    M=tuple(pairs(s,partial=partial))
    words=tuple(_pack(word(m,L),s) for m in M)
    return Code(L,s,M,words,int.from_bytes(bytes([1])*len(L),"little"))


def audit(book):
    best=len(book.rows)+1
    witness=None
    for i,j in combinations(range(len(book.candidates)),2):
        k=_distance(book.packed_words[i],book.packed_words[j],book.mask)
        if k<best:
            best=k
            witness=(book.candidates[i],book.candidates[j])
            if not k:
                break
    return Audit(best,witness)


def decode(book,measurements):
    exact=tuple(map(_q,measurements))
    if len(exact)!=len(book.rows):
        raise ValueError("one normalized cubic reading per row required")
    target=_pack(tuple((x+F(1,2))//1 for x in exact),book.s)
    best=len(exact)+1
    found=[]
    for M,w in zip(book.candidates,book.packed_words):
        d=_distance(target,w,book.mask)
        if d<best:
            best=d
            found=[M]
        elif d==best:
            found.append(M)
    return Decode(best,tuple(found))


def weights(groups,matching):
    """Exact thermal example with unit masses, root 0, group i plus leaf 1+2i."""
    H={}
    used=set()
    for i,j,p in matching:
        if not (0<=i<j<groups) or p not in (-1,1) or i in used or j in used:
            raise ValueError("expected a signed partial matching")
        used.update((i,j))
        H[i,j]=p
    W={}
    for i in range(groups):
        u,v=1+2*i,2+2*i
        W[0,u]=W[0,v]=F(i+1)
        W[u,v]=F(groups+1-i,2)
    for i,j in combinations(range(groups),2):
        p=H.get((i,j),0)
        for a,b in product((0,1),repeat=2):
            W[1+2*i+a,1+2*j+b]=F(2-p*(-1)**(a+b))
    return W


def cubic_energy(W,levels):
    P=dict(W)
    for i,d in enumerate(levels):
        P[0,1+2*i]+=_q(d)
    x={v:-w for (u,v),w in P.items() if u==0}
    x[0]=-sum(x.values())
    return sum(w*(x[u]-x[v])**2 for (u,v),w in P.items())
