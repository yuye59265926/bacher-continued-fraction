"""Exact optimality/phase-graph certificates for rank-two refresh optimization.

Input a candidate canonical positive reversible model with one or two
weighted next-label rays per label, and nonnegative rational multipliers on
unordered tight blocks. The tool checks the concave log-endpoint optimality
balance, then returns the active phase graph with rational gains and
one-sided boundary arcs. It does not solve for unknown factors or KKT
multipliers, and does not optimize actual mixing time.

    python critical_refresh_phases.py demo
    python critical_refresh_phases.py boundary
    python critical_refresh_phases.py json input.json

JSON keys slices (lists of [weight, probability ray]) and multipliers
(lists of [a,b,weight] with a<=b); exact rational strings or integers.
Python standard library only.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
from argparse import ArgumentParser
import json


def audit(slices,multipliers):
    m=len(slices)
    F=tuple(tuple((Q(w),tuple(map(Q,r))) for w,r in S) for S in slices)
    if not m or any(len(S) not in (1,2) or len(S)==2 and S[0][1]==S[1][1] for S in F):
        raise ValueError("need one or two distinct endpoint rays per label")
    if any(w<=0 or len(r)!=m or min(r)<=0 or sum(r)!=1 for S in F for w,r in S):
        raise ValueError("endpoint masses and ray entries must be positive")
    total=sum(w for S in F for w,r in S)
    F=tuple(tuple((w/total,r) for w,r in S) for S in F)
    p=tuple(tuple(sum(w*r[b] for w,r in S) for b in range(m)) for S in F)
    if any(p[a][b]!=p[b][a] for a,b in product(range(m),repeat=2)):
        raise ValueError("asymmetric pair masses")
    mu=tuple(tuple(x/sum(row) for x in row) for row in p)
    ell=tuple(tuple(min(r[b] for w,r in S) for b in range(m)) for S in F)
    phase=[];g=[]
    for a in range(m):
        la=[];ga=[]
        for b in range(m):
            g0=(mu[a][b]-ell[a][b])/ell[a][b]
            la.append(next(i for i,(w,r) in enumerate(F[a]) if r[b]==ell[a][b])
                      if g0 else None)
            ga.append(g0)
        phase.append(tuple(la))
        g.append(tuple(ga))
    c=tuple(tuple(ell[a][b]*ell[b][a]/p[a][b] for b in range(m)) for a in range(m))
    floor=min(min(row) for row in c)
    balance={};arcs=[];flat=[]
    active=set()
    for a,b,w in multipliers:
        w=Q(w)
        if w<0 or not 0<=a<=b<m:
            raise ValueError("invalid unordered multiplier")
        if w==0:
            continue
        if c[a][b]!=floor:
            raise ValueError("positive multiplier on non-tight block")
        active.add((a,b))
        if not g[a][b] and not g[b][a]:
            flat.append((a,b))
            continue
        for i,j in ((a,b),(b,a)):
            u=(i,phase[i][j]) if g[i][j] else None
            v=(j,1-phase[j][i]) if g[j][i] else None
            sent,arrived=w*g[i][j],w*g[j][i]
            if u is not None:
                balance[u]=balance.get(u,Q(0))-sent
            if v is not None:
                balance[v]=balance.get(v,Q(0))+arrived
            arcs.append(dict(start=u,end=v,sent=sent,arrived=arrived,
                             gain=arrived/sent if u is not None and v is not None else None,
                             labels=(i,j)))
    if not active or any(balance.values()):
        raise ValueError("no nontrivial balanced multiplier certificate")
    S=tuple((a,w,r) for a,Fb in enumerate(F) for w,r in Fb)
    P=tuple(tuple(r[b]*v*s[a]/p[a][b] for b,v,s in S) for a,w,r in S)
    return dict(P=P,pi=tuple(w for a,w,r in S),labels=tuple(a for a,w,r in S),
                rays=tuple(r for a,w,r in S),arcs=tuple(arcs),
                active_blocks=tuple(sorted(active)),flat_blocks=tuple(flat),
                floor=floor,all_block_floors=c,pairs=p)


def cycle_gain(certificate,phase_path):
    """Product gain on a supplied closed phase walk."""
    W=tuple(map(tuple,phase_path))
    if len(W)<2 or W[0]!=W[-1]:
        raise ValueError("phase walk is not closed")
    A={(e["start"],e["end"]):e["gain"] for e in certificate["arcs"] if e["gain"] is not None}
    return prod(A[u,v] for u,v in zip(W,W[1:]))


def demo():
    z=((Q(1,5),Q(1,10),-Q(3,10)),
       (-Q(13,45),Q(4,45),Q(1,5)),
       (Q(3,35),-Q(1,5),Q(4,35)))
    S=tuple(tuple((Q(1,6),tuple((1+s*x)/3 for x in row)) for s in (-1,1)) for row in z)
    return audit(S,[(0,0,Q(220,63)),(0,1,1),(1,2,Q(13,8)),(0,2,Q(13,3))])


def boundary():
    return audit([[(Q(1,5),(Q(7,8),Q(1,16),Q(1,16))),
                   (Q(3,10),(Q(1,4),Q(3,8),Q(3,8)))],
                  [(Q(1,4),(Q(1,2),Q(1,4),Q(1,4)))],
                  [(Q(1,4),(Q(1,2),Q(1,4),Q(1,4)))]],
                 [(0,0,3),(0,1,2)])


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("demo","boundary","json"))
    p.add_argument("file",nargs="?")
    a=p.parse_args()
    try:
        if a.mode=="demo" and a.file is None:
            Z=demo()
            Z["source_gain"]=cycle_gain(Z,[(0,0),(1,0),(2,0),(0,0)])
            Z["sink_gain"]=cycle_gain(Z,[(0,1),(2,1),(1,1),(0,1)])
        elif a.mode=="boundary" and a.file is None:
            Z=boundary()
        elif a.mode=="json" and a.file is not None:
            with open(a.file,encoding="utf-8") as fd:
                D=json.load(fd,parse_float=str)
            Z=audit(D["slices"],D["multipliers"])
        else:
            raise ValueError("use demo/boundary without a file, or json with a file")
        print(json.dumps(Z,default=str))
    except (ValueError,TypeError,KeyError,OSError) as e:
        p.error(str(e))


if __name__=="__main__":
    main()
