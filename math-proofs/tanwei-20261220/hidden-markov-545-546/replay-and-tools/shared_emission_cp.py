"""Exact positive reversible HMM shared-factor compiler.

Each input slices[a] is a list of [positive weight, positive prediction
probability vector] giving D_a=sum weight*r*r^T. Total weight is
normalized. Groups merge equal rays only within predecessor twin
classes. Does not find an unknown simultaneous CP factorization or
certify a supplied table is already an actual second-order process.

    python shared_emission_cp.py split '[2,1]'
    python shared_emission_cp.py compile factors.json
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json


def table_twins(D,p):
    m=len(p)
    signatures={}
    groups=[]
    owner=[]
    for a in range(m):
        key=tuple(D[b][a][c]/p[a][b] for b in range(m) for c in range(m))
        if key not in signatures:
            signatures[key]=len(groups)
            groups.append([])
        i=signatures[key]
        groups[i].append(a)
        owner.append(i)
    return groups,owner


def profile_conflict(p,classes,a,b):
    """A cross ratio proving no positive factor can be shared, or None."""
    for C in classes:
        for i,j in combinations(C,2):
            if p[i][a]*p[j][b]!=p[j][a]*p[i][b]:
                return i,j
    return None


def compile_shared(slices,expected=None):
    m=len(slices)
    if not m:
        raise ValueError("empty alphabet")
    allrows=[]
    for a,rows in enumerate(slices):
        if not rows:
            raise ValueError("each label needs a positive-weight factor")
        for w,ray in rows:
            w=Q(w)
            r=tuple(map(Q,ray))
            if len(r)!=m or w<=0 or min(r)<=0 or sum(r)!=1:
                raise ValueError("need positive weights and strictly positive probability rays")
            allrows.append((a,w,r))
    mass=sum(w for a,w,r in allrows)
    fine=tuple((a,w/mass,r) for a,w,r in allrows)
    D=tuple(tuple(tuple(sum(w*r[i]*r[j] for c,w,r in fine if c==a)
                        for j in range(m)) for i in range(m)) for a in range(m))
    if expected is not None and D!=tuple(tuple(tuple(map(Q,row)) for row in d) for d in expected):
        raise ValueError("factors do not match supplied normalized triples")
    p=tuple(tuple(sum(D[a][i][b] for i in range(m)) for b in range(m)) for a in range(m))
    if any(p[a][b]!=p[b][a] for a,b in combinations(range(m),2)):
        raise ValueError("inconsistent pair marginals")
    twins,owner=table_twins(D,p)
    groups=[];lookup={}
    for i,(a,w,r) in enumerate(fine):
        key=(owner[a],r)
        if key not in lookup:
            lookup[key]=len(groups)
            groups.append([])
        groups[lookup[key]].append(i)
    def fine_row(i):
        a,w,r=fine[i]
        return tuple(r[b]*v*s[a]/p[a][b] for b,v,s in fine)
    ct=[]
    for G in groups:
        row=fine_row(G[0])
        if any(fine_row(i)!=row for i in G):
            raise ArithmeticError("certified twins should make the fine rows identical")
        ct.append(tuple(sum(row[i] for i in F) for F in groups))
    pi=tuple(sum(fine[i][1] for i in G) for G in groups)
    emissions=tuple(tuple(sum(fine[i][1] for i in G if fine[i][0]==a)/z for a in range(m))
                    for z,G in zip(pi,groups))
    return dict(P=tuple(ct),pi=pi,emissions=emissions,triples=D,pairs=p,
                twins=twins,source_factors=len(fine),grouped_states=len(groups),
                groups=groups)


def split_example(sizes):
    """r base symbols split into specified numbers of independent synonyms."""
    if len(sizes)<2 or any(not isinstance(s,int) or s<1 for s in sizes):
        raise ValueError("need at least two positive integer split sizes")
    r=len(sizes)
    parent=tuple(b for b,num in enumerate(sizes) for _ in range(num))
    split=tuple(Q(1,sizes[b]) for b in parent)
    return [[(split[a]/(r*r),[Q(1+int(p==b),r+1)*z for b,z in zip(parent,split)])
             for p in range(r)] for a in range(len(parent))]


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("split","compile"))
    p.add_argument("item")
    a=p.parse_args()
    try:
        if a.mode=="split":
            fs=split_example(json.loads(a.item))
        else:
            with open(a.item,encoding="utf-8") as handle:
                fs=json.load(handle,parse_float=str)
        print(json.dumps(compile_shared(fs),default=str))
    except (ValueError,ZeroDivisionError,OSError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
