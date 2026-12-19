"""Author exact replay for #546; put A69 beside this file as
shared_emission_cp.py. All tested probabilities use rational arithmetic."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import product
import json
import sys

from shared_emission_cp import (compile_shared, main, profile_conflict,
                                split_example)


def obs(data,w):
    P,pi,E=(data[k] for k in ("P","pi","emissions"))
    if not w:
        return Q(1)
    u=[p*e[w[0]] for p,e in zip(pi,E)]
    for b in w[1:]:
        u=[e[b]*sum(x*y for x,y in zip(row,u)) for row,e in zip(zip(*P),E)]
    return sum(u)


def rough(d,w):
    p,D=d["pairs"],d["triples"]
    if not w:
        return Q(1)
    if len(w)==1:
        return sum(p[w[0]])
    h=p[w[0]][w[1]]
    for i,a,b in zip(w,w[1:],w[2:]):
        h*=D[a][i][b]/p[i][a]
    return h


def verify_hidden(data):
    P,pi,E=(data[k] for k in ("P","pi","emissions"))
    assert sum(pi)==1 and all(sum(row)==1 and min(row)>0 for row in P)
    assert all(sum(row)==1 and min(row)>=0 for row in E)
    assert all(pi[i]*P[i][j]==pi[j]*P[j][i] for i,j in product(range(len(pi)),repeat=2))
    n=0
    for w in product(range(len(E[0])),repeat=4):
        assert obs(data,w)==rough(data,w)==obs(data,w[::-1])
        n+=1
    assert any(data["triples"][a][i][j]/data["pairs"][i][a] !=
               data["triples"][a][k][j]/data["pairs"][k][a]
               for i,j,a,k in product(range(len(E[0])),repeat=4))
    return n


def determinant(A):
    L=[list(row) for row in A]
    det=Q(1)
    for i in range(len(L)):
        j=next((j for j in range(i,len(L)) if L[j][i]),None)
        if j is None:
            return Q(0)
        if j!=i:
            L[i],L[j]=L[j],L[i]
            det=-det
        d=L[i][i]
        det*=d
        for j in range(i+1,len(L)):
            t=L[j][i]/d
            L[j]=[a-t*b for a,b in zip(L[j],L[i])]
    return det


def split_controls():
    n=0
    for sizes in ([2,1],[3,2],[2,1,2],[2,2,1,1]):
        r=len(sizes)
        d=compile_shared(split_example(sizes))
        assert d["grouped_states"]==r*r and d["source_factors"]==r*sum(sizes)
        assert [len(a) for a in d["twins"]]==list(sizes)
        assert all(determinant([[D[i][j] for j in offsets(sizes)] for i in offsets(sizes)])
                   for D in d["triples"])
        n+=verify_hidden(d)
        # Deterministically forgetting synonym names leaves full-rank r^2 Hankel block.
        d0=compile_shared(split_example([1]*r))
        pairs=list(product(range(r),repeat=2))
        H=[[rough(d0,u+v) for v in pairs] for u in pairs]
        assert determinant(H)
    return n


def offsets(sizes):
    return [sum(sizes[:j]) for j in range(len(sizes))]


def incompatible():
    R=((3,1,1),(1,2,1),(1,1,3))
    mass=sum(map(sum,R))
    rows=[]
    for a in range(3):
        tot=sum(R[a])
        h=Q(R[a][0]+R[a][1],tot)
        eta=min(h,1-h)/4
        rows.append([])
        for s in (-1,1):
            x=h+s*eta
            v=[x*Q(R[a][i],R[a][0]+R[a][1]) for i in (0,1)]+[1-x]
            rows[a].append((Q(tot,2*mass),v))
    d=compile_shared(rows)
    assert d["twins"]==[[0,1],[2]] and d["grouped_states"]==6
    conflict=profile_conflict(d["pairs"],d["twins"],0,1)
    assert conflict==(0,1)
    return verify_hidden(d)


def no_merge_and_cli():
    # Same ray appears in two non-twin slices; merging is not licensed.
    base=(Q(1,2),Q(1,2))
    fs=[[(Q(1,4),base),(Q(1,4),(Q(3,4),Q(1,4)))],
        [(Q(1,4),base),(Q(1,4),(Q(1,4),Q(3,4)))]]
    d=compile_shared(fs)
    assert d["twins"]==[[0],[1]] and d["grouped_states"]==4
    n=verify_hidden(d)
    old=sys.argv
    try:
        sys.argv=["shared_emission_cp.py","split","[2,1]"]
        f=StringIO()
        with redirect_stdout(f):
            main()
        dd=json.loads(f.getvalue())
        assert dd["grouped_states"]==4 and dd["source_factors"]==6
    finally:
        sys.argv=old
    return n


if __name__=="__main__":
    print(f"four split alphabets; {split_controls()} length-four stochastic word checks; four full-rank projected Hankel minors")
    print(f"one pair-profile obstruction and {incompatible()} word checks")
    print(f"one equal-ray/non-twin control and {no_merge_and_cli()} word checks; one CLI")
