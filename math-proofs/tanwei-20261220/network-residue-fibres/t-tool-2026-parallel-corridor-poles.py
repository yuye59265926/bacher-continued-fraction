"""A290: exact finite spectral grouping of disjoint parallel paths.

Inputs are (positive eigenvalues lambda, nonzero signed cross residues) of
one measured pair, not raw data. The physical no-overlap/rank-one certificate
is provided by the model and total known hidden order, not tested here.
"""
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from math import prod


def _f(x):
    if isinstance(x,float):
        raise ValueError("supply an exact rational, not float")
    return F(x)


def _rows(poles, residue):
    poles, residue = tuple(map(_f,poles)),tuple(map(_f,residue))
    if len(poles)!=len(residue) or any(t<=0 for t in poles) or not all(residue):
        raise ValueError("expected positive poles and nonzero cross residues")
    if len(set(poles))!=len(poles):
        raise ValueError("distinct eigenvalues required")
    return tuple(sorted(zip(poles,residue)))


@dataclass(frozen=True)
class Group:
    eigenvalues: tuple
    numerator: F


@dataclass(frozen=True)
class Covers:
    solutions: tuple
    exhausted: bool


@dataclass(frozen=True)
class Pairs:
    count: int
    witness: tuple


def _bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b


def _small(rows):
    if len(rows)>16:
        raise ValueError("finite A290 table limited to 16 poles (not the pair counter)")
    sums = [F(0)]*(1<<len(rows))
    for mask in range(1,len(sums)):
        b = mask & -mask
        sums[mask] = sums[mask^b]+rows[b.bit_length()-1][1]
    return sums


def _group(rows, mask):
    pairs = [rows[i] for i in _bits(mask)]
    vals = tuple(t for t,_ in pairs)
    numer = [a*prod(v-t for v in vals if v!=t) for t,a in pairs]
    if numer and numer[0]>0 and all(x==numer[0] for x in numer):
        return Group(vals,numer[0])
    return None


def atomic_certificate(poles,residue):
    """Returns unique groups under the sufficient disjoint-atom test, else None."""
    rows = _rows(poles,residue)
    sums = _small(rows)
    # Every proper submask is strictly smaller as an integer.
    atoms, union, answer = [],0,[]
    for mask in range(1,len(sums)):
        if sums[mask] or any((a&mask)==a for a in atoms):
            continue
        if union&mask:
            return None
        group = _group(rows,mask)
        if group is None:
            return None
        atoms.append(mask)
        union |= mask
        answer.append(group)
    for i in _bits((len(sums)-1)^union):
        t,a = rows[i]
        if a<=0:
            return None
        answer.append(Group((t,),a))
    return tuple(sorted(answer,key=lambda g:g.eigenvalues))


def covers(poles,residue,sizes=None,limit=2):
    """Return up to limit witnesses, with exhaustion status; lengths optional."""
    if type(limit) is not int or limit<1:
        raise ValueError("positive integer limit required")
    rows = _rows(poles,residue)
    sums = _small(rows)
    allowed = None if sizes is None else {}
    if sizes is not None:
        for k in sizes:
            if type(k) is not int or k<1:
                raise ValueError("lengths count positive internal vertices")
            allowed[k] = allowed.get(k,0)+1
        if sum(k*v for k,v in allowed.items())!=len(rows):
            return Covers((),True)
    by_first = [[] for _ in rows]
    for mask in range(1,len(sums)):
        k = mask.bit_count()
        if (k>1 and sums[mask]) or (allowed is not None and k not in allowed):
            continue
        a = _group(rows,mask)
        if a is not None:
            by_first[(mask&-mask).bit_length()-1].append((mask,a,k))
    seen = []

    def visit(left,answer):
        if not left:
            seen.append(tuple(answer))
            return
        i = (left&-left).bit_length()-1
        for mask,a,k in by_first[i]:
            if mask&left!=mask or (allowed is not None and allowed[k]==0):
                continue
            if allowed is not None:
                allowed[k]-=1
            visit(left^mask,answer+[a])
            if allowed is not None:
                allowed[k]+=1
            if len(seen)>limit:
                return

    visit(len(sums)-1,[])
    return Covers(tuple(seen[:limit]),len(seen)<=limit)


def paired_length_two(poles,residue):
    """Exact count (without corridor labels) under strictly two hidden vertices."""
    rows = _rows(poles,residue)
    bins = defaultdict(lambda: ([],[]))
    for t,a in rows:
        bins[abs(a)][0 if a>0 else 1].append(t)
    count,witness = 1,[]
    for a,(pos,neg) in bins.items():
        if len(pos)!=len(neg):
            return Pairs(0,())
        # Sorting #eligible windows and two-pointer count; witnesses stay linear.
        pos = sorted(pos,reverse=True)
        neg = sorted(neg,reverse=True)
        eligible = 0
        for j,t in enumerate(pos):
            while eligible<len(neg) and neg[eligible]>t:
                eligible += 1
            new = eligible-j
            if new<=0:
                return Pairs(0,())
            count *= new
            v = neg[j]
            witness.append(Group((t,v),a*(v-t)))
    return Pairs(count,tuple(sorted(witness,key=lambda group:group.eigenvalues)))
